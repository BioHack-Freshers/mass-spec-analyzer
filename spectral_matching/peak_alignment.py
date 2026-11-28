"""Exact one-to-one intensity-dot alignment on a sparse m/z overlap graph."""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from heapq import heappop, heappush
import math

Peak = tuple[float, float]
Pair = tuple[int, int]


def validate_peaks(peaks: Sequence[Peak]) -> None:
    """Require finite, positive masses and finite, nonnegative intensities."""
    for mass, intensity in peaks:
        if not math.isfinite(mass) or mass <= 0:
            raise ValueError("peak masses must be positive and finite")
        if not math.isfinite(intensity) or intensity < 0:
            raise ValueError("peak intensities must be nonnegative and finite")


def validate_tolerance(tolerance: float) -> None:
    if not math.isfinite(tolerance) or tolerance < 0:
        raise ValueError("m/z tolerance must be nonnegative and finite")


def mass_tolerance(reference_mz: float, tolerance: float, ppm: float | None = None) -> float:
    """Calculate the allowed error at a reference mass.

    A supplied ppm limit replaces the absolute limit. The mass window always
    uses reference m/z, avoiding a choice of tolerance based on the result.
    """
    validate_tolerance(tolerance)
    if ppm is None:
        return tolerance
    validate_tolerance(ppm)
    width = reference_mz * (ppm * 1e-6)
    if not math.isfinite(width):
        raise ValueError("ppm window must be finite")
    return width


def candidate_indices(
    reference: Sequence[Peak], experiment: Sequence[Peak], tolerance: float,
    *, ppm: float | None = None,
) -> list[list[int]]:
    """Find positive-intensity experimental neighbors for each reference peak.

    The last check enforces the same absolute-error boundary as direct scoring.
    The outward search guard prevents the bisect interval from losing an edge
    when its floating-point bounds are rounded toward the reference mass.
    """
    validate_tolerance(tolerance)
    if ppm is not None:
        validate_tolerance(ppm)
    validate_peaks(reference)
    validate_peaks(experiment)
    ordered = sorted((mass, index) for index, (mass, intensity) in
                     enumerate(experiment) if intensity > 0)
    masses = [mass for mass, _ in ordered]
    candidates: list[list[int]] = []
    # Expand the tolerance before adding/subtracting it. Expanding only the
    # computed bounds can be too narrow when mass minus tolerance cancels.
    for mass, intensity in reference:
        if intensity == 0:
            candidates.append([])
            continue
        width = mass_tolerance(mass, tolerance, ppm)
        search_tolerance = math.nextafter(width, math.inf)
        lower = math.nextafter(mass - search_tolerance, -math.inf)
        upper = math.nextafter(mass + search_tolerance, math.inf)
        left = bisect_left(masses, lower)
        right = bisect_right(masses, upper)
        candidates.append(sorted(index for hit, index in ordered[left:right]
                                 if abs(hit - mass) <= width))
    return candidates


def _intensities_as_integers(intensities: Sequence[float], indices: Sequence[int]) -> dict[int, int]:
    """Scale binary floats to a shared power of two for exact comparisons."""
    ratios = [float(intensities[i]).as_integer_ratio() for i in indices]
    largest = max((denominator.bit_length() for _, denominator in ratios), default=1)
    return {index: numerator << (largest - denominator.bit_length())
            for index, (numerator, denominator) in zip(indices, ratios)}


@dataclass(slots=True)
class _Edge:
    target: int
    reverse: int
    capacity: int
    cost: int


def _add_edge(graph: list[list[_Edge]], start: int, end: int, cost: int) -> _Edge:
    edge = _Edge(end, len(graph[end]), 1, cost)
    graph[end].append(_Edge(start, len(graph[start]), 0, -cost))
    graph[start].append(edge)
    return edge


def _solve_component(
    left: list[int],
    neighbors: Sequence[Sequence[int]],
    reference_weights: dict[int, int],
    experimental_weights: dict[int, int],
    mass_quality: Callable[[int, int], int] | None,
) -> list[Pair]:
    """Solve maximum-weight sparse assignment via shortest augmenting paths.

    Costs are integers with a common scale. Initial vertex potentials make
    reduced costs nonnegative, so each augmenting path uses Dijkstra's
    algorithm. Stop when another match would lower the total objective.
    """
    right = sorted({right_index for index in left for right_index in neighbors[index]})
    if len(left) == 1:
        right_index = max(right, key=lambda j: (experimental_weights[j], mass_quality(left[0], j) if mass_quality else 0))
        return [(left[0], right_index)]
    if len(right) == 1:
        left_index = max(left, key=lambda i: (reference_weights[i], mass_quality(i, right[0]) if mass_quality else 0))
        return [(left_index, right[0])]

    # Make support and mass accuracy subordinate to the exact integer
    # intensity-product objective, even across a whole component.
    links = min(len(left), len(right))
    support_weight = links * 1_000_000_000 + 1 if mass_quality else 0
    intensity_weight = links * (support_weight + 1_000_000_000) + 1 if mass_quality else 1
    right_nodes = {original: 1 + len(left) + index for index, original in enumerate(right)}
    source, sink = 0, 1 + len(left) + len(right)
    graph: list[list[_Edge]] = [[] for _ in range(sink + 1)]
    potentials = [0] * len(graph)
    assignments: list[tuple[int, int, _Edge]] = []
    for node, original in enumerate(left, 1):
        _add_edge(graph, source, node, 0)
        for other in neighbors[original]:
            end = right_nodes[other]
            value = reference_weights[original] * experimental_weights[other] * intensity_weight
            if mass_quality:
                value += support_weight + mass_quality(original, other)
            cost = -value
            potentials[end] = min(potentials[end], cost)
            assignments.append((original, other, _add_edge(graph, node, end, cost)))
    for node in right_nodes.values():
        _add_edge(graph, node, sink, 0)
    potentials[sink] = min(potentials[node] for node in right_nodes.values())

    while True:
        distances: list[int | None] = [None] * len(graph)
        previous: list[tuple[int, int] | None] = [None] * len(graph)
        distances[source] = 0
        pending = [(0, source)]
        while pending:
            distance, node = heappop(pending)
            if distance != distances[node]:
                continue
            for edge_index, edge in enumerate(graph[node]):
                if not edge.capacity:
                    continue
                target = edge.target
                reduced_cost = edge.cost + potentials[node] - potentials[target]
                alternate = distance + reduced_cost
                if distances[target] is None or alternate < distances[target]:
                    distances[target] = alternate
                    previous[target] = node, edge_index
                    heappush(pending, (alternate, target))
        sink_distance = distances[sink]
        if sink_distance is None or sink_distance + potentials[sink] - potentials[source] > 0:
            break
        for node, distance in enumerate(distances):
            if distance is not None:
                potentials[node] += distance
        node = sink
        while node != source:
            predecessor = previous[node]
            assert predecessor is not None
            prior, edge_index = predecessor
            edge = graph[prior][edge_index]
            edge.capacity = 0
            graph[node][edge.reverse].capacity = 1
            node = prior

    return [(i, j) for i, j, edge in assignments if not edge.capacity]


def align_peaks(reference: Sequence[Peak], experiment: Sequence[Peak],
                tolerance: float = 0.1, *, ppm: float | None = None,
                neighbor_indices: Sequence[Sequence[int]] | None = None,
                reference_intensities: Sequence[float] | None = None,
                experimental_intensities: Sequence[float] | None = None,
                tie_break_mass: bool = False) -> list[Pair]:
    """Maximise summed intensity products over eligible one-to-one pairs.

    Each connected component is solved independently, using only mass-eligible
    edges. Returned zero-based indices refer to the original input order.
    With mass tie-breaking, equally weighted solutions prefer more matches
    and then higher summed normalized mass accuracy.
    """
    neighbors = (candidate_indices(reference, experiment, tolerance, ppm=ppm)
                 if neighbor_indices is None else neighbor_indices)
    by_experimental: dict[int, list[int]] = defaultdict(list)
    for left, choices in enumerate(neighbors):
        for right in choices:
            by_experimental[right].append(left)
    if not by_experimental:
        return []

    if reference_intensities is None:
        reference_intensities = tuple(intensity for _, intensity in reference)
    if experimental_intensities is None:
        experimental_intensities = tuple(intensity for _, intensity in experiment)
    reference_weights = _intensities_as_integers(reference_intensities,
                                                    [i for i, choices in enumerate(neighbors) if choices])
    experimental_weights = _intensities_as_integers(experimental_intensities, list(by_experimental))
    def mass_quality(i: int, j: int) -> int:
        mass = reference[i][0]
        width = mass_tolerance(mass, tolerance, ppm)
        return round((1 - abs(experiment[j][0] - mass) / width) * 1_000_000_000) if width else 1_000_000_000

    seen_left: set[int] = set()
    seen_right: set[int] = set()
    output: list[Pair] = []
    for start, choices in enumerate(neighbors):
        if not choices or start in seen_left:
            continue
        seen_left.add(start)
        component = [start]
        # Lists can grow as we traverse; each reference and experimental index
        # is visited once across the graph.
        for index in component:
            for right in neighbors[index]:
                if right not in seen_right:
                    seen_right.add(right)
                    for left in by_experimental[right]:
                        if left not in seen_left:
                            seen_left.add(left)
                            component.append(left)
        output.extend(_solve_component(sorted(component), neighbors,
                                       reference_weights, experimental_weights,
                                       mass_quality if tie_break_mass else None))
    return sorted(output)
