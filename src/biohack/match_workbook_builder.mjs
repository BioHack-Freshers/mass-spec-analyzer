import fs from 'node:fs/promises';
import { Workbook, SpreadsheetFile } from '@oai/artifact-tool';

const [input, output] = process.argv.slice(2);
const payload = JSON.parse(await fs.readFile(input, 'utf8'));
const workbook = Workbook.create();
const sheet = workbook.worksheets.add('Ranked spectra');
sheet.showGridLines = false;
const data = [payload.headers, ...payload.rows];
if (payload.rows.length) sheet.getRange(`A2:A${data.length}`).setNumberFormat('@');
sheet.getRangeByIndexes(0, 0, data.length, 7).values = data;
sheet.getRange(`A1:G${data.length}`).format.font = { name: 'Arial', size: 10 };
sheet.getRange('A1:G1').format = { fill: '#233E56', font: { name: 'Arial', size: 10, bold: true, color: '#FFFFFF' } };
sheet.getRange('A:A').format.columnWidth = 17;
sheet.getRange('B:B').format.columnWidth = 52;
sheet.getRange('C:G').format.columnWidth = 21;
if (payload.rows.length) {
  sheet.getRange(`A2:A${data.length}`).setNumberFormat('@');
  sheet.getRange(`C2:C${data.length}`).setNumberFormat('0.00');
  sheet.getRange(`D2:D${data.length}`).setNumberFormat('0');
  sheet.getRange(`E2:F${data.length}`).setNumberFormat('0.0000');
  sheet.getRange(`G2:G${data.length}`).setNumberFormat('0');
}
sheet.freezePanes.freezeRows(1);
workbook.recalculate();
const inspected = await workbook.inspect({kind:'table',range:`Ranked spectra!A1:G${Math.min(8, data.length)}`,include:'values',tableMaxRows:8,tableMaxCols:7});
await fs.writeFile(`${output}.inspect.json`, inspected.ndjson);
const image = await workbook.render({sheetName:'Ranked spectra',range:`A1:G${Math.min(8, data.length)}`,scale:1,format:'png'});
await fs.writeFile(`${output}.preview.png`,new Uint8Array(await image.arrayBuffer()));
const file = await SpreadsheetFile.exportXlsx(workbook);
await file.save(output);
