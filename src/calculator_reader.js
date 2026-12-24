// Reads a table of patients (.csv, .tsv or .xlsx) in the browser and recognises its columns. No dependencies; nothing is sent anywhere.
// Inserted in index.html by build_app.py and tested with tests/reader_test.mjs.
const FIELDS = [
  { key: 'fvc', label: 'FVC', unit: '% predicted', required: true, min: 15, max: 130, names: ['FVC', 'FVC (%)', 'FVC % predicted', 'ppFVC', 'CVF (%)', 'Capacidad vital forzada (%)'],
    re: /^(pp|pct|percent)?(fvc|cvf|forcedvitalcapacity|capacidadvitalforzada)(pp|pct|percent|pred|predicted|predicho|predicha|delpredicho|porcentaje|porciento|basal|baseline|pre|aj)*$/ },
  { key: 'dlco', label: 'DLCO', unit: '% predicted', required: true, min: 5, max: 130, names: ['DLCO', 'DLCO (%)', 'DLCO aj (%)', 'DLCOc % predicted', 'TLCO (%)', 'Capacidad de difusión (%)'],
    re: /^(pp|pct|percent)?(dlco|tlco|difusiondeco|capacidaddedifusion|diffusingcapacity|difusion)(sb|c|co|cor|corr|corrected|corregida|corregido|aj|adj|adjusted|ajustada|ajustado|hb|porhb|pp|pct|percent|pred|predicted|predicho|predicha|delpredicho|porcentaje|porciento|basal|baseline|forcarbonmonoxide|demonoxidodecarbono)*$/ },
  { key: 'pad', label: 'Pulmonary artery diameter, CT', unit: 'mm', min: 10, max: 70, names: ['PA diameter (mm)', 'PA_diam', 'mPAD', 'Diámetro AP (mm)', 'Diámetro de la arteria pulmonar (mm)'],
    re: /^(m?padiam(eter)?|mpad|diam(eter)?m?pa|(main)?pulmonaryartery(trunk)?diam(eter)?|diam(etro)?(dela|del|de)?(ap|tap|arteriapulmonar|troncopulmonar|troncodelaarteriapulmonar)|(ap|arteriapulmonar|troncopulmonar)diam(etro)?)(ct|tc|tac)?$/ },
  { key: 'spap', label: 'Echocardiographic systolic pressure', unit: 'mmHg', min: 10, max: 130, names: ['sPAP', 'sPAP echo', 'RVSP', 'PASP', 'PSAP', 'PSAP eco', 'Presión sistólica de la arteria pulmonar'],
    re: /^(echo|eco)?(e?spap|e?psap|e?pasp|paps|rvsp|psvd|systolicpap|systolicpulmonaryarterypressure|presionsistolica(dela|de)?arteriapulmonar)(echo|eco|echocardiography|ecocardiograma|ecocardiografia|estimated|estimada)?$/ },
  { key: 'bnp', label: 'BNP', unit: 'pg/mL', min: 1, max: 10000, names: ['BNP', 'BNP (pg/mL)', 'Péptido natriurético tipo B'], re: /^(bnp|btypenatriureticpeptide|brainnatriureticpeptide|peptidonatriureticocerebral|peptidonatriureticotipob)$/ },
  { key: 'sw', label: "Tricuspid S′", unit: 'cm/s', min: 2, max: 30, names: ["S' (cm/s)", "RV S'", 'S wave', 'Tricuspid S', 'Onda S tricuspídea (cm/s)'],
    re: /^(s|rvs|srv|svd|stdi|tdis|sprime|swave|rvswave|tricuspids(wave|prime)?|swavetricuspid|ondas|ondas(del)?(vd|tricusp[a-z]*)|stricusp[a-z]*)$/ },
  { key: 'rvmid', label: 'RV mid-diameter', unit: 'cm', min: 1, max: 9, names: ['RV mid diameter (cm)', 'RV mid', 'RVD2', 'VD diam medio', 'Diámetro medio del VD (cm)'],
    re: /^(rvmid(cavity|ventricular)?(diam(eter)?)?|midrv(diam(eter)?)?|rvd2|(vd)?diam(etro)?medio(del|de)?(vd|ventriculoderecho)?|vdmedio|vddiam(etro)?medio)$/ },
  { key: 'aa', label: 'Alveolar–arterial O₂ gradient', unit: 'mmHg', min: 0, max: 90, names: ['A-a gradient', 'AaDO2', 'P(A-a)O2', 'Gradiente A-a', 'Gradiente alveolo-arterial'],
    re: /^(aagradient|aado2|daao2|paao2|aao2(gradient)?|gradienteaa(o2)?|gaa|alveolararterial(o2|oxygen)?gradient|gradientealveol[oa]arterial(deo2|deoxigeno)?)$/ },
  { key: 'spo2', label: 'Resting SpO₂', unit: '%', min: 70, max: 100, names: ['SpO2', 'SaO2', 'SpO2 rest', 'SpO2 reposo', 'Saturación de oxígeno'],
    re: /^(resting)?(spo2|sao2|sato2|so2|oxygensaturation|saturacion(deo2|deoxigeno|o2)?)(rest|resting|atrest|reposo|enreposo|basal|baseline|aa|aireambiente|roomair)*$/ },
  { key: 'mpap', label: 'Measured mPAP, catheterisation', unit: 'mmHg', compare: true, min: 5, max: 120, names: ['mPAP', 'PmAP', 'PAPm', 'Presión media de la arteria pulmonar'],
    re: /^(mpap|pmap|papm|ppam|pamp|meanpap|meanpulmonaryarterypressure|presion(arterial)?(pulmonar)?media(dela|de)?(arteriapulmonar)?)(rhc|cath|cate|cateterismo)?$/ },
  { key: 'id', label: 'Patient code', unit: '', names: ['ID', 'Patient', 'Case', 'Paciente', 'Folio'], re: /^(id|no|num|numero|(id)?(patient|paciente|subject|sujeto|case|caso|folio|code|codigo)(id|no|num|number|code)?)$/ },
];
const plain = s => String(s ?? '').normalize('NFD').replace(/[\u0300-\u036f]/g, '').replace(/₂/g, '2').replace(/[′’´`‘]/g, "'").replace(/[–—−]/g, '-').toLowerCase().trim();
// name without units, and what the units say
function header(raw) {
  let s = plain(raw); const u = {};
  if (/[<>≤≥]|\b[012]\s*=/.test(s)) return { c: '', flag: true };
  if (/\bkpa\b/.test(s)) u.kpa = true;
  if (/ml\s*\/\s*min|mmol/.test(s)) u.absolute = true;
  if (/(\(|\[|,|_|\s)(l|lt|lts|liters?|litres?|litros?|ml)(\)|\]|\s|$)/.test(s)) u.litres = true;
  if (/(\(|\[|,|_|\s)mm(\)|\]|\s|$)/.test(s)) u.mm = true;
  if (/(\(|\[|,|_|\s)cm(\)|\]|\s|$)/.test(s)) u.cm = true;
  s = s.replace(/(pg|ng)\s*\/\s*ml|cm\s*\/\s*se?g?|m\s*\/\s*s\b|ml\s*\/\s*min(\s*\/\s*mm\s*hg)?|mm\s*hg|\bkpa\b/g, ' ');
  if (/\//.test(s)) return { c: '', ratio: true };
  s = s.replace(/(\(|\[|,|_|\s)(mm|cm|l|lt|lts|liters?|litres?|litros?|ml)(?=\)|\]|\s|$)/g, ' ');
  return { c: s.replace(/[^a-z0-9]/g, ''), u };
}
function distance(a, b) {
  let p = Array.from({ length: b.length + 1 }, (_, i) => i);
  for (let i = 1; i <= a.length; i++) { const q = [i]; for (let j = 1; j <= b.length; j++) q[j] = Math.min(p[j] + 1, q[j - 1] + 1, p[j - 1] + (a[i - 1] !== b[j - 1])); p = q; }
  return p[b.length];
}
// why a column that looks like an input is not one
function reason(raw) {
  const h = header(raw), s = plain(raw).replace(/[^a-z0-9]/g, '');
  if (h.flag) return 'yes/no or class, not a measurement';
  if (h.ratio) return 'ratio';
  if (/probnp/.test(s)) return 'NT-proBNP is not BNP';
  if (/(spo2|sao2|sat)/.test(s) && /(nadir|min|c6m|6m|walk|caminata|exerc|ejerc)/.test(s)) return 'saturation on exercise, not at rest';
  if (h.u.litres && /^(fvc|cvf|capacidadvital|forcedvital)/.test(h.c)) return 'in litres; % predicted is needed';
  if (h.u.absolute && /(dlco|tlco|difus|diffus)/.test(h.c)) return 'absolute value; % predicted is needed';
  return '';
}
// column index of each field: { key: { col, how, others } }
function recognise(headers) {
  const H = headers.map(header), M = {}, taken = new Set(), usable = i => H[i].c && !reason(headers[i]);
  for (const f of FIELDS) {
    const hits = H.map((h, i) => i).filter(i => usable(i) && !taken.has(i) && f.re.test(H[i].c));
    if (hits.length) { M[f.key] = { col: hits[0], how: 'name', others: hits.slice(1) }; hits.forEach(i => taken.add(i)); }
  }
  for (const f of FIELDS) {      // misspelled long names
    if (M[f.key] || f.key === 'id') continue;
    const T = f.names.map(n => header(n).c).filter(n => n.length >= 8);
    const i = H.findIndex((h, k) => usable(k) && !taken.has(k) && h.c.length >= 8 && T.some(n => distance(n, h.c) <= 2));
    if (i >= 0) { M[f.key] = { col: i, how: 'similar', others: [] }; taken.add(i); }
  }
  return M;
}
const EMPTY = /^(|na|n\/a|nan|null|none|nd|n\.d\.|s\/d|sd|sin dato|no disponible|missing|-+|\.|\?)$/;
function number(v, key) {      // number, null (empty) or NaN (not a number)
  if (typeof v === 'number') return Number.isFinite(v) ? v : NaN;
  let s = plain(v).replace(/[\s\u00a0%]/g, ''); if (EMPTY.test(plain(v)) || EMPTY.test(s)) return null;
  if (/^-?\d{1,3}(,\d{3})+(\.\d+)?$/.test(s) && (key === 'bnp' || /\./.test(s) || (s.match(/,/g) || []).length > 1)) s = s.replace(/,/g, '');
  else if (/^-?\d{1,3}(\.\d{3})+,\d+$/.test(s)) s = s.replace(/\./g, '').replace(',', '.');
  else if (/^-?\d+,\d+$/.test(s)) s = s.replace(',', '.');
  return /^-?(\d+\.?\d*|\.\d+)(e[+-]?\d+)?$/.test(s) ? parseFloat(s) : NaN;
}
// values of a field in its own unit, with a count of what could not be used
function column(rows, col, f, raw) {
  const v = rows.map(r => number(r[col], f.key)), ok = v.filter(Number.isFinite), u = header(raw).u || {}, s = [...ok].sort((a, b) => a - b), med = s[s.length >> 1];
  let k = 1, note = '';
  if (ok.length) {
    if ((f.key === 'fvc' || f.key === 'dlco' || f.key === 'spo2') && s[s.length - 1] <= 1.5) { k = 100; note = 'fractions read as %'; }
    else if (f.key === 'fvc' && med < 10) return { values: v.map(() => null), n: 0, blank: 0, bad: ok.length, out: 0, note: 'the values look like litres; % predicted is needed' };
    if (f.key === 'pad' && (u.cm || med < 8)) { k = 10; note = 'cm converted to mm'; }
    if (f.key === 'rvmid' && (u.mm || med > 10)) { k = 0.1; note = 'mm converted to cm'; }
    if (u.kpa && ['aa', 'spap', 'mpap'].includes(f.key)) { k = 7.50062; note = 'kPa converted to mmHg'; }
  }
  let blank = 0, bad = 0, out = 0;
  const values = v.map(x => { if (x === null || (f.key === 'bnp' && x === 0)) { blank++; return null; } if (Number.isNaN(x)) { bad++; return null; }
    x = Math.round(x * k * 1e6) / 1e6; if (x < f.min || x > f.max) { out++; return null; } return x; });
  return { values, n: values.filter(x => x !== null).length, blank, bad, out, note };
}
// ---------------------------------------------------------------- files
class FileError extends Error {}
function delimited(text, sep) {
  const R = []; let r = [], c = '', q = false;
  for (let i = 0; i < text.length; i++) {
    const ch = text[i];
    if (q) { if (ch === '"') { if (text[i + 1] === '"') { c += '"'; i++; } else q = false; } else c += ch; }
    else if (ch === '"' && c.trim() === '') { q = true; c = ''; }
    else if (ch === sep) { r.push(c); c = ''; }
    else if (ch === '\n' || ch === '\r') { if (ch === '\r' && text[i + 1] === '\n') i++; r.push(c); R.push(r); r = []; c = ''; }
    else c += ch;
  }
  if (c !== '' || r.length) { r.push(c); R.push(r); }
  if (q) throw new FileError('The file has a quotation mark that is never closed.');
  return R;
}
function decode(b) {
  if (b[0] === 0xff && b[1] === 0xfe) return new TextDecoder('utf-16le').decode(b);
  if (b[0] === 0xfe && b[1] === 0xff) return new TextDecoder('utf-16be').decode(b);
  try { return new TextDecoder('utf-8', { fatal: true }).decode(b); } catch { return new TextDecoder('windows-1252').decode(b); }      // Excel in Spanish saves CSV like this
}
const LIMIT = 60e6;
async function inflate(b) {
  let D; try { D = new DecompressionStream('deflate-raw'); } catch { throw new FileError('This browser cannot open .xlsx files. Update it, or save the table as .csv.'); }
  const rd = new Blob([b]).stream().pipeThrough(D).getReader(), P = []; let n = 0;
  for (;;) { const { done, value } = await rd.read(); if (done) break; n += value.length; if (n > LIMIT) { rd.cancel(); throw new FileError('The workbook is too large.'); } P.push(value); }
  const o = new Uint8Array(n); let k = 0; for (const p of P) { o.set(p, k); k += p.length; } return o;
}
async function unzip(b) {
  const v = new DataView(b.buffer, b.byteOffset, b.byteLength); let e = b.length - 22;
  while (e >= 0 && v.getUint32(e, true) !== 0x06054b50) e--;
  if (e < 0) throw new FileError('The file is damaged or is not an Excel workbook.');
  const Z = {}; let p = v.getUint32(e + 16, true);
  for (let i = 0, n = v.getUint16(e + 10, true); i < n; i++) {
    if (v.getUint32(p, true) !== 0x02014b50) throw new FileError('The workbook is damaged.');
    const L = v.getUint16(p + 28, true), at = v.getUint32(p + 42, true);
    Z[new TextDecoder().decode(b.subarray(p + 46, p + 46 + L))] = { m: v.getUint16(p + 10, true), n: v.getUint32(p + 20, true), at };
    p += 46 + L + v.getUint16(p + 30, true) + v.getUint16(p + 32, true);
  }
  return async name => { const z = Z[name]; if (!z) return null; const a = z.at + 30 + v.getUint16(z.at + 26, true) + v.getUint16(z.at + 28, true), d = b.subarray(a, a + z.n);
    return new TextDecoder().decode(z.m === 0 ? d : await inflate(d)); };
}
const unesc = s => s.replace(/&(#x[0-9a-f]+|#\d+|lt|gt|amp|quot|apos);/gi, (_, e) => e[0] === '#' ? String.fromCodePoint(e[1].toLowerCase() === 'x' ? parseInt(e.slice(2), 16) : +e.slice(1)) : { lt: '<', gt: '>', amp: '&', quot: '"', apos: "'" }[e.toLowerCase()]);
const texts = x => [...x.replace(/<(?:\w+:)?rPh[\s>][\s\S]*?<\/(?:\w+:)?rPh>/g, '').matchAll(/<(?:\w+:)?t(?:\s[^>]*)?>([\s\S]*?)<\/(?:\w+:)?t>/g)].map(m => unesc(m[1])).join('');
const attr = (s, a) => { const m = s.match(new RegExp(`(?:^|\\s)${a}="([^"]*)"`)); return m ? unesc(m[1]) : undefined; };
async function workbook(b) {
  const get = await unzip(b), wb = await get('xl/workbook.xml'); if (!wb) throw new FileError('The file is not an Excel workbook (.xlsx).');
  const rel = {}; for (const m of (await get('xl/_rels/workbook.xml.rels') || '').matchAll(/<(?:\w+:)?Relationship\s([^>]*)>/g)) rel[attr(m[1], 'Id')] = attr(m[1], 'Target');
  const ss = [...(await get('xl/sharedStrings.xml') || '').matchAll(/<(?:\w+:)?si(?:\s[^>]*)?>([\s\S]*?)<\/(?:\w+:)?si>/g)].map(m => texts(m[1])), S = [];
  for (const m of wb.matchAll(/<(?:\w+:)?sheet\s([^>]*)>/g)) {
    const t = rel[attr(m[1], 'r:id')]; if (!t || /hidden/i.test(attr(m[1], 'state') || '')) continue;
    const x = await get(t[0] === '/' ? t.slice(1) : 'xl/' + t); if (!x) continue; const R = [];
    for (const r of x.matchAll(/<(?:\w+:)?row(?:\s[^>]*?)?>([\s\S]*?)<\/(?:\w+:)?row>/g)) {
      const row = []; let k = -1;
      for (const c of r[1].matchAll(/<(?:\w+:)?c(\s[^>]*?)?(?:\/>|>([\s\S]*?)<\/(?:\w+:)?c>)/g)) {
        const a = c[1] || '', ref = attr(a, 'r'), ty = attr(a, 't'); k = ref ? [...ref.replace(/\d/g, '')].reduce((s, q) => s * 26 + q.charCodeAt(0) - 64, 0) - 1 : k + 1; if (k > 2000) continue;
        const w = (c[2] || '').match(/<(?:\w+:)?v(?:\s[^>]*)?>([\s\S]*?)<\/(?:\w+:)?v>/);
        row[k] = ty === 'inlineStr' ? texts(c[2] || '') : !w ? '' : ty === 's' ? ss[+w[1]] ?? '' : ty === 'str' || ty === 'e' || ty === 'b' ? unesc(w[1]) : +w[1];
      }
      R.push(Array.from(row, q => q ?? ''));
    }
    S.push({ name: attr(m[1], 'name'), rows: R });
  }
  if (!S.length) throw new FileError('The workbook has no visible sheet.');
  return S;
}
// the header is the row, among the first 15, where most fields are recognised
function table(rows) {
  let best = { score: -1 };
  for (let i = 0; i < Math.min(15, rows.length); i++) {
    const M = recognise(rows[i].map(String)), s = Object.keys(M).length + (M.fvc ? 3 : 0) + (M.dlco ? 3 : 0); if (rows[i].some(x => String(x).trim()) && s > best.score) best = { score: s, i, M };
  }
  if (best.score < 0) return null;
  const headers = rows[best.i].map(x => String(x).replace(/\s+/g, ' ').trim()), n = headers.length;
  return { score: best.score, headers, map: best.M, rows: rows.slice(best.i + 1).filter(r => r.slice(0, n).some(x => String(x ?? '').trim() !== '')) };
}
async function readTable(name, bytes) {
  const ext = (name.match(/\.([^.]+)$/) || [, ''])[1].toLowerCase(), b = new Uint8Array(bytes);
  if (ext === 'xls') throw new FileError('Old Excel files (.xls) are not accepted. Open it in Excel and save it as .xlsx or .csv.');
  if (!['csv', 'tsv', 'xlsx'].includes(ext)) throw new FileError(`Format not accepted${ext ? ` (.${ext})` : ''}. Use a .csv, .tsv or .xlsx file.`);
  if (!b.length) throw new FileError('The file is empty.');
  if (b.length > 20e6) throw new FileError('The file is larger than 20 MB.');
  let T;
  if (ext === 'xlsx') {
    if (b[0] !== 0x50 || b[1] !== 0x4b) throw new FileError('The name ends in .xlsx but the content is not an Excel workbook (or it has a password).');
    const S = (await workbook(b)).map(s => ({ ...table(s.rows), sheet: s.name })).filter(s => s.headers); T = S.sort((x, y) => y.score - x.score)[0];
  } else {
    const t = decode(b).replace(/^\ufeff/, '');
    if (/^(PK\u0003|%PDF|\u00d0\u00cf|\{\\rtf)/.test(t) || /[\u0000\ufffd]/.test(t.slice(0, 5000)) || /^\s*<(!doctype|html|\?xml)/i.test(t)) throw new FileError(`The name ends in .${ext} but the content is not a text table.`);
    T = ['\t', ';', ',', '|'].map(sep => { try { return table(delimited(t.replace(/^sep=.\r?\n/i, ''), sep)); } catch (e) { if (sep === (ext === 'tsv' ? '\t' : ',')) return { error: e }; return null; } }).filter(Boolean)
      .sort((x, y) => (y.score ?? -1) - (x.score ?? -1) || (y.headers?.length ?? 0) - (x.headers?.length ?? 0))[0];
    if (T && T.error) throw T.error;
  }
  if (!T || !T.headers) throw new FileError('The file has no table.');
  if (!T.rows.length) throw new FileError('The file has column names but no rows of data.');
  if (T.rows.length > 5000) throw new FileError('The file has more than 5000 rows.');
  return T;
}
