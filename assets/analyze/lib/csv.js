// Minimal, dependency-free CSV parser/serializer. Handles quoted fields,
// embedded commas/newlines, and doubled-quote escaping.

export function parseCSV(text) {
  const rows = [];
  let row = [], field = "", inQuotes = false;
  let i = 0;
  const n = text.length;
  while (i < n) {
    const ch = text[i];
    if (inQuotes) {
      if (ch === '"') {
        if (text[i + 1] === '"') { field += '"'; i += 2; continue; }
        inQuotes = false; i++; continue;
      }
      field += ch; i++; continue;
    }
    if (ch === '"') { inQuotes = true; i++; continue; }
    if (ch === ",") { row.push(field); field = ""; i++; continue; }
    if (ch === "\r") { i++; continue; }
    if (ch === "\n") {
      row.push(field); rows.push(row); row = []; field = ""; i++; continue;
    }
    field += ch; i++;
  }
  if (field.length || row.length) { row.push(field); rows.push(row); }
  while (rows.length && rows[rows.length - 1].every((c) => c === "")) rows.pop();
  if (rows.length === 0) return { header: [], rows: [] };
  const header = rows[0].map((h) => h.trim());
  const body = rows.slice(1).map((r) => {
    const obj = {};
    header.forEach((h, idx) => { obj[h] = r[idx] === undefined ? "" : r[idx]; });
    return obj;
  });
  return { header, rows: body };
}

// Detect columns that are purely numeric (or blank) across all rows.
export function numericColumns(header, rows) {
  const numeric = [];
  for (const h of header) {
    let ok = true, sawValue = false;
    for (const r of rows) {
      const v = r[h];
      if (v === "" || v === undefined) continue;
      sawValue = true;
      if (!Number.isFinite(Number(v))) { ok = false; break; }
    }
    if (ok && sawValue) numeric.push(h);
  }
  return numeric;
}

export function toCSV(header, rows) {
  const esc = (v) => {
    if (v === null || v === undefined) return "";
    const s = String(v);
    return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s;
  };
  const lines = [header.map(esc).join(",")];
  for (const r of rows) lines.push(header.map((h) => esc(r[h])).join(","));
  return lines.join("\n");
}
