import fs from 'node:fs/promises';
import { Workbook, SpreadsheetFile } from '@oai/artifact-tool';

const [input, directory] = process.argv.slice(2);
const payload = JSON.parse(await fs.readFile(input, 'utf8'));
async function build(name, headers, rows, file) {
  const workbook = Workbook.create();
  const sheet = workbook.worksheets.add(name);
  sheet.showGridLines = false;
  const data = [headers, ...rows];
  sheet.getRangeByIndexes(0, 0, data.length, headers.length).values = data;
  const header = sheet.getRangeByIndexes(0, 0, 1, headers.length);
  header.format = { fill: '#233E56', font: { name: 'Arial', bold: true, color: '#FFFFFF', size: 10 } };
  sheet.getRangeByIndexes(0, 0, data.length, headers.length).format.columnWidth = 22;
  sheet.freezePanes.freezeRows(1);
  workbook.recalculate();
  const inspection = await workbook.inspect({kind:'table', range:`${name}!A1:C${Math.min(data.length, 8)}`, include:'values', tableMaxRows:8, tableMaxCols:3});
  await fs.writeFile(`${directory}/${file}.inspect.json`, inspection.ndjson);
  const preview = await workbook.render({sheetName:name, range:`A1:C${Math.min(data.length, 12)}`, scale:1, format:'png'});
  await fs.writeFile(`${directory}/${file}.preview.png`, new Uint8Array(await preview.arrayBuffer()));
  const blob = await SpreadsheetFile.exportXlsx(workbook);
  await blob.save(`${directory}/${file}.xlsx`);
}
await build('Peaks', ['Spectrum ID','m/z','Relative intensity'], payload.peaks, 'spectrum_peaks');
await build('Quality control', payload.qc_headers, payload.qc_rows, 'quality_control');
