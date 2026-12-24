// Column recognition and file formats of the calculator (src/calculator_reader.js). Run with: node tests/reader_test.mjs
import { readFileSync } from 'node:fs';
import assert from 'node:assert/strict';
const src = readFileSync(new URL('../src/calculator_reader.js', import.meta.url), 'utf8');
const { recognise, readTable, column, FIELDS } = new Function(src + '; return { recognise, readTable, column, FIELDS };')();
const F = Object.fromEntries(FIELDS.map(f => [f.key, f])), enc = s => new TextEncoder().encode(s);
const one = h => Object.keys(recognise([h]))[0];
const NAMES = {
  fvc: ['FVC (%)', 'fvc_pct', 'CVF % pred', 'FVC % predicted', 'FVCpp'], dlco: ['DLCO (%)', 'DLCO aj (%)', 'DLCO % pred', 'TLCO %'],
  pad: ['PA_diam', 'Diámetro AP (mm)', 'mPAD', 'PA diameter'], spap: ['sPAP', 'PSAP', 'RVSP', 'sPAP echo (mmHg)'], bnp: ['BNP (pg/mL)', 'bnp'],
  sw: ["S' (cm/s)", 'ONDA S TRICUSPIUDEA (CM/S)', 'S wave'], rvmid: ['VD DIAM MEDIO', 'RV mid diameter (cm)'], spo2: ['SpO2 rest (%)', 'SpO2'], mpap: ['mPAP', 'PAPm', 'PmAP'],
};
for (const [k, L] of Object.entries(NAMES)) for (const h of L) assert.equal(one(h), k, `${h} -> ${one(h)}`);
for (const h of ['BNP >50 pg/mL (1=si, 2=no)', 'NT-proBNP', 'FVC%/DLCO%', 'FVC (L)', 'TAPSE/PSAP', 'PAD', 'C6M (nadir %)', 'VD DIAM BASAL', 'Edad']) assert.equal(one(h), undefined, `${h} -> ${one(h)}`);
for (const f of FIELDS) for (const h of f.names) assert.equal(one(h), f.key, `documented name ${h}`);
let T = await readTable('a.csv', enc('ID;FVC (%);DLCO (%);PA diameter (cm)\nx;55,2;30;3,2\ny;300;;abc\n'));
assert.equal(T.rows.length, 2);
let c = column(T.rows, T.map.fvc.col, F.fvc, 'FVC (%)'); assert.deepEqual([c.values, c.out], [[55.2, null], 1]);
c = column(T.rows, T.map.pad.col, F.pad, 'PA diameter (cm)'); assert.deepEqual([c.values, c.bad], [[32, null], 1]);
T = await readTable('a.tsv', enc('FVC\tDLCO\n55\t30\n')); assert.deepEqual(Object.keys(T.map).sort(), ['dlco', 'fvc']);
for (const [n, b] of [['a.xls', 'x'], ['a.pdf', '%PDF'], ['a.xlsx', 'FVC,DLCO\n1,2'], ['a.csv', '%PDF-1.4'], ['a.csv', ''], ['a.csv', 'FVC,DLCO\n'], ['noextension', 'x']]) await assert.rejects(readTable(n, enc(b)), undefined, n);
console.log('reader: all checks passed');
