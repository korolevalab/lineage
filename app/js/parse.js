// Parse consumer raw DNA files. Every format becomes (chrom, pos, genotype) rows on the
// forward strand of GRCh37. Mirrors pipeline/rawfile.py.

const CHROM = { X: 23, Y: 24, XY: 25, MT: 26, M: 26 };
for (let i = 1; i <= 26; i++) CHROM[String(i)] = i;

// Unpack the first file of a .zip (stored or deflated), or a .gz, in the browser or Node.
export async function readUpload(buffer) {
  const bytes = new Uint8Array(buffer);
  if (bytes[0] === 0x50 && bytes[1] === 0x4b && bytes[2] === 0x03 && bytes[3] === 0x04) {
    return decodeText(await unzipFirst(bytes));
  }
  if (bytes[0] === 0x1f && bytes[1] === 0x8b) {
    return decodeText(await inflate(bytes, "gzip"));
  }
  return decodeText(bytes);
}

function decodeText(bytes) {
  return new TextDecoder("utf-8").decode(bytes).replace(/^﻿/, "");
}

async function inflate(bytes, format) {
  const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream(format));
  return new Uint8Array(await new Response(stream).arrayBuffer());
}

async function unzipFirst(bytes) {
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  // end of central directory: the last 0x06054b50 signature
  let eocd = -1;
  for (let i = bytes.length - 22; i >= Math.max(0, bytes.length - 65557); i--) {
    if (view.getUint32(i, true) === 0x06054b50) { eocd = i; break; }
  }
  if (eocd < 0) throw new Error("zip");
  const entries = view.getUint16(eocd + 10, true);
  let p = view.getUint32(eocd + 16, true);
  for (let e = 0; e < entries; e++) {
    if (view.getUint32(p, true) !== 0x02014b50) throw new Error("zip");
    const method = view.getUint16(p + 10, true);
    const csize = view.getUint32(p + 20, true);
    const nameLen = view.getUint16(p + 28, true);
    const extraLen = view.getUint16(p + 30, true);
    const commentLen = view.getUint16(p + 32, true);
    const local = view.getUint32(p + 42, true);
    const name = new TextDecoder().decode(bytes.subarray(p + 46, p + 46 + nameLen));
    p += 46 + nameLen + extraLen + commentLen;
    if (name.endsWith("/") || name.startsWith("__MACOSX")) continue;
    const start = local + 30 + view.getUint16(local + 26, true) + view.getUint16(local + 28, true);
    const data = bytes.subarray(start, start + csize);
    if (method === 0) return data;
    if (method === 8) return inflate(data, "deflate-raw");
    throw new Error("zip-method");
  }
  throw new Error("zip-empty");
}

// rows: {chrom: Uint8Array, pos: Uint32Array, geno: Array of 2-letter strings or ""}
// want: optional Set of rsIDs whose genotypes are also kept by name (for trait SNPs)
export function parseRaw(text, want = null) {
  const header = [];
  const chrom = [], pos = [], geno = [];
  const byRsid = new Map();
  let format = null;
  let start = 0;
  const n = text.length;
  while (start < n) {
    let end = text.indexOf("\n", start);
    if (end < 0) end = n;
    let line = text.slice(start, end).trim();
    start = end + 1;
    if (!line) continue;
    if (line[0] === "#") { if (header.length < 40) header.push(line); continue; }
    const sep = line.includes("\t") ? "\t" : ",";
    const parts = line.split(sep).map((s) => s.trim().replace(/^"|"$/g, ""));
    const first = parts[0].toLowerCase();
    if (first === "rsid" || first === "snp" || first === "name") {
      format = parts.length >= 5 && parts[3].toLowerCase() === "allele1" ? "ancestry" : "columns";
      continue;
    }
    let g;
    if (parts.length >= 5 && (format === "ancestry" || (format === null && parts[3].length === 1 && parts[4].length === 1))) {
      g = parts[3] + parts[4];
    } else if (parts.length >= 4) {
      g = parts[3];
    } else continue;
    const c = CHROM[parts[1].toUpperCase().replace(/^CHR/, "")];
    if (c === undefined || !/^\d+$/.test(parts[2])) continue;
    g = g.toUpperCase().replace(/0/g, "-");
    if (g.length === 1 && "ACGT".includes(g)) g = g + g;
    chrom.push(c);
    pos.push(+parts[2]);
    geno.push(/^[ACGT]{2}$/.test(g) ? g : "");
    if (want && want.has(parts[0])) byRsid.set(parts[0], /^[ACGT]{2}$/.test(g) ? g : "");
  }
  const joined = header.join(" ").toLowerCase();
  let build = null;
  if (/build ?37|grch37|hg19|build37/.test(joined)) build = 37;
  else if (/build ?38|grch38|hg38|build38/.test(joined)) build = 38;
  let vendor = "unknown";
  if (/myheritage/.test(joined)) vendor = "MyHeritage";
  else if (/23andme/.test(joined)) vendor = "23andMe";
  else if (/ancestrydna|ancestry\.com/.test(joined) || format === "ancestry") vendor = "AncestryDNA";
  else if (/living ?dna/.test(joined)) vendor = "LivingDNA";
  else if (/family ?tree ?dna|ftdna/.test(joined)) vendor = "FamilyTreeDNA";
  return { chrom: Uint8Array.from(chrom), pos: Uint32Array.from(pos), geno, build, vendor, byRsid };
}
