#!/usr/bin/env python3
"""Run the standalone progressive matcher on explicitly selected local inputs."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import asdict, fields
from itertools import islice
import json
import multiprocessing
import os
from pathlib import Path
import shlex
import sys
import tempfile
import time

from spectral_matching.checkpoint import Checkpoint
from spectral_matching.input_loader import load_experimental, iter_simplified
from spectral_matching.progressive_search import (
    ExperimentalIndex, Settings, complete_reference_alternatives, refine_spectrum, screen_references,
    structure_key_factory,
)
from spectral_matching.reference_index import ReferenceChangedError, ReferenceIndex, source_fingerprint
from spectral_matching.reporting import export_reports
from spectral_matching.similarity import MODELS

REPOSITORY = Path(__file__).resolve().parent
DEFAULT_OUTPUT = Path('cache/progressive_matching')
RUN_VERSION = 2
_worker_index = None


def _private(path: Path) -> Path:
    destination = path.expanduser().resolve()
    if destination == REPOSITORY or REPOSITORY in destination.parents:
        roots = [REPOSITORY / name for name in ('cache', 'outputs')]
        if not any(root in destination.parents for root in roots):
            raise ValueError('choose a run directory under cache/ or outputs/ for project-local results')
    return destination


def _json_file(destination: Path, data: dict) -> None:
    fd, temporary = tempfile.mkstemp(dir=destination.parent, prefix='.progressive-')
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as stream:
            json.dump(data, stream, indent=2, ensure_ascii=False, allow_nan=False)
            stream.write('\n')
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, destination)
    finally:
        Path(temporary).unlink(missing_ok=True)


def _rss() -> str:
    try:
        import resource
        value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return f'{value / (1024**2 if sys.platform == "darwin" else 1024):.1f} MiB peak driver RSS'
    except ImportError:
        return 'peak process RSS unavailable on this platform'


def _start_worker(mgf: Path, indexed: Path) -> None:
    global _worker_index
    _worker_index = ReferenceIndex(mgf, indexed)


def _refine(experiment, shortlist, index, settings: Settings) -> dict:
    try:
        return refine_spectrum(experiment, shortlist, index, settings)
    except ReferenceChangedError:
        raise
    except (OSError, ValueError) as error:
        return {'spectrum_id': experiment.spectrum_id, 'category': 'Unresolved',
                'reason': f'Could not refine this spectrum: {error}', 'experimental_peaks': experiment.peaks,
                'extraction_quality': experiment.metadata.get('extraction_quality'),
                'best': None, 'second': None, 'candidates': [], 'history': [], 'score_gap': None}


def _worker_refine(task: tuple) -> dict:
    experiment, shortlist, settings = task
    return _refine(experiment, shortlist, _worker_index, settings)


def _settings_from_dict(raw: dict) -> Settings:
    settings = dict(raw)
    for key in ('screen_weights', 'final_weights', 'combined_weights'):
        settings[key] = tuple(settings[key])
    settings['progression'] = tuple(tuple(item) for item in settings['progression'])
    return Settings(**settings)


def run(experimental: Path, simplified: Path, mgf: Path, output: Path, *,
        spectrum_id: str | None = None, all_spectra: bool = False,
        settings: Settings = Settings(), html_report: bool = False, resume: bool = False,
        workers: int = 1, index_path: Path | None = None, fresh_index: bool = False,
        benchmark_reference_sha256: str | None = None) -> dict[str, Path]:
    """Run a selected spectrum or a batch. Resume requires the same inputs and scoring."""
    if workers < 1:
        raise ValueError('workers must be positive')
    if all_spectra and spectrum_id is not None:
        raise ValueError('choose --all or one --spectrum-id')
    if fresh_index and index_path is not None:
        raise ValueError('choose a reusable index path or --fresh-index')
    paths = [Path(path).expanduser().resolve(strict=True) for path in (experimental, simplified, mgf)]
    output = _private(Path(output))
    if resume and (output / 'run_config.json').is_file():
        saved = json.loads((output / 'run_config.json').read_text(encoding='utf-8'))
        if saved.get('version', 1) != RUN_VERSION:
            raise ValueError('this checkpoint uses older scoring; choose a new output directory. The MGF index can be reused with --index.')
    if output.exists() and not resume and any(output.iterdir()):
        raise FileExistsError('output directory is nonempty; choose a new directory or use --resume')
    spectra = load_experimental(paths[0])
    ids = sorted(spectra)
    if not all_spectra:
        spectrum_id = spectrum_id if spectrum_id is not None else ids[0]
        if spectrum_id not in spectra:
            raise ValueError(f'spectrum ID {spectrum_id!r} does not occur in the experimental file')
        ids = [spectrum_id]
    selected = {sid: spectra[sid] for sid in ids}
    key_for, key_description = structure_key_factory(settings.canonicalize)
    config = {'version': RUN_VERSION, 'experimental': str(paths[0]), 'simplified': str(paths[1]), 'mgf': str(paths[2]),
              'settings': asdict(settings), 'spectrum_id': spectrum_id, 'all_spectra': all_spectra,
              'index_path': str(Path(index_path).expanduser().resolve()) if index_path else None,
              'fresh_index': fresh_index, 'html_report': html_report, 'workers': workers}
    reusable_index = _private(Path(index_path)) if index_path else output / 'reference.sqlite3'
    if reusable_index in paths:
        raise ValueError('the reference index path must be separate from all input files')
    if reusable_index in {output / n for n in ('checkpoint.sqlite3', 'run-lock.sqlite3', 'run_config.json')}:
        raise ValueError('the reference index path is reserved by the run')
    dependencies = [source_fingerprint(path) for path in paths]
    if benchmark_reference_sha256 is not None and dependencies[2] != benchmark_reference_sha256:
        raise ValueError('the supplied benchmark summary used a different reference MGF')
    output.mkdir(parents=True, exist_ok=True, mode=0o700)
    started = time.perf_counter()
    print(f'Selected {len(ids):,} spectrum IDs using {key_description}', flush=True)
    with ExitStack() as stack:
        identity = json.loads(json.dumps({'version': RUN_VERSION, 'settings': asdict(settings), 'spectrum_ids': ids,
                                         'inputs': dependencies, 'structure_keys': key_description}))
        checkpoint = stack.enter_context(Checkpoint(output / 'checkpoint.sqlite3', identity, resume=resume))
        _json_file(output / 'run_config.json', config)
        def progress(message: str) -> None:
            print(f'{message} | {_rss()}', flush=True)
        if fresh_index:
            folder = Path(stack.enter_context(tempfile.TemporaryDirectory(prefix='.reference-', dir=output)))
            actual_index = folder / 'reference.sqlite3'
        else:
            actual_index = reusable_index
        index = stack.enter_context(ReferenceIndex(
            paths[2], actual_index, progress=lambda count: progress(f'Indexed {count:,} MGF blocks')))
        if index.source_sha256 != dependencies[2]:
            raise ValueError('the MGF changed during startup')
        progress('Reused reference index' if index.reused else 'Reference index ready')
        experimental_index = ExperimentalIndex(selected)
        shortlists = screen_references(iter_simplified(paths[1]), experimental_index,
                                       settings, checkpoint, key_for, progress=progress, interval=2000)
        complete_reference_alternatives(iter_simplified(paths[1]), experimental_index, shortlists,
                                        settings, checkpoint, key_for, progress=progress, interval=2000)
        done = checkpoint.done_ids()
        todo = [(selected[sid], shortlists.get(sid, {}), settings) for sid in ids if sid not in done]
        if workers > 1 and len(todo) > 1:
            pool = stack.enter_context(ProcessPoolExecutor(
                max_workers=workers, mp_context=multiprocessing.get_context('spawn'),
                initializer=_start_worker, initargs=(paths[2], actual_index)))
            pending = iter(todo)
            def results():
                while window := tuple(islice(pending, workers * 2)):
                    yield from pool.map(_worker_refine, window)
            refined = results()
        else:
            refined = (_refine(spectrum, shortlist, index, settings) for spectrum, shortlist, settings in todo)
        refine_start = time.perf_counter()
        for count, result in enumerate(refined, 1):
            checkpoint.record(result)
            rate = count / max(time.perf_counter() - refine_start, 1e-9)
            progress(f'[{len(done)+count:,}/{len(ids):,}] {result["spectrum_id"]}: {result["category"]} ({rate:.1f} spectra/s)')
        files = export_reports(checkpoint.results(), output, html_report=html_report)
        progress(f'Completed {len(ids):,} spectra in {time.perf_counter()-started:.1f}s this invocation')
    for path in files.values():
        print(path.resolve())
    return files


def _progression(text: str) -> tuple[tuple[int, int], ...]:
    try:
        return tuple(tuple(int(value.strip()) for value in item.split(':')) for item in text.split(','))
    except ValueError as error:
        raise argparse.ArgumentTypeError('use peak:count pairs, for example 3:10,5:5,10:3,15:2') from error


def _arguments() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('experimental', 'simplified', 'reference', 'output', 'index'):
        parser.add_argument('--' + name, type=Path)
    parser.add_argument('--benchmark-summary', type=Path,
                        help='use the measured tuning winner from a local benchmark_summary.json')
    target = parser.add_mutually_exclusive_group()
    target.add_argument('--spectrum-id')
    target.add_argument('--all', action='store_true', default=None)
    for option in ('resume', 'html', 'fresh-index', 'synthetic'):
        parser.add_argument('--' + option, action='store_true', default=None)
    parser.add_argument('--conservative', action=argparse.BooleanOptionalAction, default=None)
    parser.add_argument('--canonicalize', action=argparse.BooleanOptionalAction, default=None,
                        help='canonicalize SMILES using RDKit (default: automatic if available)')
    parser.add_argument('--workers', type=int)
    parser.add_argument('--progression', type=_progression,
                        help='peak:keep sequence (default 3:200,5:100,10:50,15:20)')
    for name in ('screen-weights', 'final-weights'):
        parser.add_argument('--' + name, type=float, nargs=3, metavar=('A', 'B', 'C'))
    parser.add_argument('--combined-weights', type=float, nargs=5, metavar=('I', 'CE', 'CR', 'M', 'W'))
    parser.add_argument('--alpha', type=float, choices=(0, .25, .5, .75, 1))
    parser.add_argument('--model', choices=MODELS)
    parser.add_argument('--ppm', '--tolerance-ppm', type=float, help='replace the absolute fragment tolerance with ppm')
    for name in ('tolerance', 'close-margin', 'precursor-tolerance', 'collision-energy-tolerance',
                 'minimum-score', 'strong-score', 'strong-coverage', 'minimum-gap', 'sparse-minimum-score'):
        parser.add_argument('--' + name, type=float)
    for name in ('extra-candidates', 'reference-alternatives', 'minimum-peaks',
                 'penalty-peaks', 'sparse-peaks', 'sparse-minimum-peaks'):
        parser.add_argument('--' + name, type=int)
    parser.add_argument('--metadata-policy', choices=('flag', 'reject'))
    return parser


def _run_arguments(args: argparse.Namespace) -> None:
    output = Path(args.output or DEFAULT_OUTPUT)
    previous = {}
    if args.resume:
        previous = json.loads((_private(output) / 'run_config.json').read_text(encoding='utf-8'))
        if previous.get('version', 1) != RUN_VERSION:
            raise ValueError('this checkpoint uses older scoring; choose a new output directory. The MGF index can be reused with --index.')
    paths = [getattr(args, argument) or previous.get(setting) for argument, setting in
             [('experimental', 'experimental'), ('simplified', 'simplified'), ('reference', 'mgf')]]
    if any(path is None for path in paths):
        raise ValueError('provide --experimental, --simplified and --reference')
    overrides = {field.name: getattr(args, field.name) for field in fields(Settings)
                 if getattr(args, field.name) is not None}
    benchmark_settings = {}
    benchmark_digest = None
    if args.benchmark_summary:
        try:
            summary = json.loads(args.benchmark_summary.expanduser().read_text(encoding='utf-8'))
            benchmark_settings = summary['selected_configuration']['settings']
            benchmark_digest = summary['source_sha256']
            if not isinstance(benchmark_settings, dict) or not isinstance(benchmark_digest, str):
                raise ValueError('expected selected settings and a reference fingerprint')
        except (KeyError, TypeError) as error:
            raise ValueError('expected a benchmark_summary.json with a selected configuration') from error
    settings = _settings_from_dict({**asdict(Settings()), **previous.get('settings', {}),
                                    **benchmark_settings, **overrides})
    index = args.index or previous.get('index_path')
    run(*(Path(path) for path in paths), output,
        spectrum_id=args.spectrum_id if args.spectrum_id is not None or args.all else previous.get('spectrum_id'),
        all_spectra=bool(args.all or (args.spectrum_id is None and previous.get('all_spectra'))),
        settings=settings, html_report=bool(args.html or previous.get('html_report')),
        resume=bool(args.resume), workers=args.workers if args.workers is not None else previous.get('workers', 1),
        index_path=Path(index) if index else None, fresh_index=bool(args.fresh_index or previous.get('fresh_index')),
        benchmark_reference_sha256=benchmark_digest)


def _pasted_path(value: str) -> Path:
    value = value.strip()
    if not value:
        raise ValueError('enter a path')
    direct = Path(value).expanduser()
    if direct.exists():
        return direct
    try:
        pieces = shlex.split(value)
    except ValueError:
        return direct
    return Path(pieces[0]).expanduser() if len(pieces) == 1 else direct


def synthetic() -> bool:
    import unittest
    suite = unittest.TestSuite(unittest.defaultTestLoader.discover(str(REPOSITORY / 'tests'), pattern=pattern)
                              for pattern in ('test_progressive_*.py', 'test_peak_alignment.py',
                                              'test_similarity.py', 'test_reference_index.py'))
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    return result.testsRun > 0 and result.wasSuccessful()


def interactive() -> None:
    paths = {}
    options = {}
    labels = dict(zip('1234', ('experimental', 'simplified', 'reference', 'output')))
    parser = _arguments()
    while True:
        try:
            print('\n1. Select experimental CSV/XLSX\n2. Select simplified reference CSV/XLSX\n'
                  '3. Select full reference MGF\n4. Select output directory\n5. Configure matching parameters\n'
                  '6. Test one experimental spectrum\n7. Process all experimental spectra\n'
                  '8. Resume interrupted processing\n9. Run synthetic verification\n0. Exit')
            choice = input('Selection: ').strip()
            if choice == '0':
                return
            if choice in labels:
                name = labels[choice]
                paths[name] = _pasted_path(input(f'{name.capitalize()} path: '))
            elif choice == '5':
                print('Use CLI options such as --tolerance 0.1 --conservative --html. Enter blank to reset.')
                proposed = vars(parser.parse_args(shlex.split(input('Options: '))))
                options = {key: value for key, value in proposed.items() if value is not None and
                           key not in (*labels.values(), 'spectrum_id', 'all', 'resume', 'synthetic')}
            elif choice == '9':
                synthetic()
            elif choice in {'6', '7', '8'}:
                current = parser.parse_args([])
                current.__dict__.update(paths)
                current.__dict__.update(options)
                if choice == '6':
                    current.spectrum_id = input('Spectrum ID (blank uses first ID): ').strip() or None
                elif choice == '7':
                    current.all = True
                else:
                    saved = _pasted_path(input('Existing run directory: '))
                    current = parser.parse_args(['--resume', '--output', str(saved)])
                _run_arguments(current)
            else:
                print('Choose a number from the menu.')
        except EOFError:
            return
        except KeyboardInterrupt:
            print('\nInterrupted. Committed results can be resumed.')
        except SystemExit:
            print('Options left unchanged.')
        except (ValueError, OSError, ImportError) as error:
            print(f'Error: {error}')


def main() -> int:
    if len(sys.argv) == 1:
        interactive()
        return 0
    parser = _arguments()
    args = parser.parse_args()
    try:
        return (0 if synthetic() else 1) if args.synthetic else (_run_arguments(args) or 0)
    except KeyboardInterrupt:
        print('\nInterrupted. Committed results can be resumed.', file=sys.stderr)
        return 130
    except (OSError, ValueError, ImportError) as error:
        parser.exit(2, f'Error: {error}\n')


if __name__ == '__main__':
    raise SystemExit(main())
