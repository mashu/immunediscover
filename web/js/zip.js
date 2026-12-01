// Several files as one .zip, to download them in one go.
//
// The files are stored as they are (most are gzipped already). Only their
// checksums are worked out here; the bytes go from the blobs straight
// into the download, so that a large file is never held in memory twice.

const TABLE = (() => {
  const table = new Uint32Array(256);
  for (let n = 0; n < 256; n += 1) {
    let c = n;
    for (let k = 0; k < 8; k += 1) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
    table[n] = c >>> 0;
  }
  return table;
})();

/** The CRC-32 of a blob, read piece by piece. */
export async function crc32(blob) {
  let crc = 0xffffffff;
  const reader = blob.stream().getReader();
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    for (let i = 0; i < value.length; i += 1) crc = TABLE[(crc ^ value[i]) & 0xff] ^ (crc >>> 8);
  }
  return (crc ^ 0xffffffff) >>> 0;
}

/** The largest size and offset a plain .zip can hold. */
const LIMIT = 0xffffffff;

/**
 * A .zip of `files` (`[{ name, blob }]`), or `null` when they are too
 * large for one (4 GB in all) and have to be downloaded one by one.
 */
export async function zipOf(files, now = new Date()) {
  const total = files.reduce((sum, file) => sum + file.blob.size + 2 * file.name.length + 200, 0);
  if (total >= LIMIT || files.length >= 0xffff) return null;
  const time = (now.getHours() << 11) | (now.getMinutes() << 5) | (now.getSeconds() >> 1);
  const date = ((Math.max(1980, now.getFullYear()) - 1980) << 9) | ((now.getMonth() + 1) << 5) | now.getDate();
  const encoder = new TextEncoder();
  const parts = [];
  const directory = [];
  let offset = 0;
  for (const file of files) {
    const name = encoder.encode(file.name);
    const crc = await crc32(file.blob);
    const size = file.blob.size;
    // version needed, flags (names in UTF-8), method (stored), time, date, crc, sizes, name length, extra length
    const common = new DataView(new ArrayBuffer(26));
    common.setUint16(0, 20, true);
    common.setUint16(2, 0x0800, true);
    common.setUint16(4, 0, true);
    common.setUint16(6, time, true);
    common.setUint16(8, date, true);
    common.setUint32(10, crc, true);
    common.setUint32(14, size, true);
    common.setUint32(18, size, true);
    common.setUint16(22, name.length, true);
    common.setUint16(24, 0, true);
    const local = new DataView(new ArrayBuffer(4));
    local.setUint32(0, 0x04034b50, true);
    parts.push(local, common, name, file.blob);
    // signature, version made by; then the common part; comment length, disk, attributes, offset
    const head = new DataView(new ArrayBuffer(6));
    head.setUint32(0, 0x02014b50, true);
    head.setUint16(4, 20, true);
    const tail = new DataView(new ArrayBuffer(14));
    tail.setUint32(10, offset, true);
    directory.push(head, common, tail, name);
    offset += 30 + name.length + size;
  }
  const directorySize = directory.reduce((sum, part) => sum + part.byteLength, 0);
  const end = new DataView(new ArrayBuffer(22));
  end.setUint32(0, 0x06054b50, true);
  end.setUint16(8, files.length, true);
  end.setUint16(10, files.length, true);
  end.setUint32(12, directorySize, true);
  end.setUint32(16, offset, true);
  return new Blob([...parts, ...directory, end], { type: 'application/zip' });
}
