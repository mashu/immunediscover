// Blocked gzip (BGZF): a gzip file made of small blocks, each unpacked by
// itself. The program writes the table of reads this way, with an index
// of where the blocks start (`.gzi`). The page can therefore show any
// part of such a table without unpacking what stands before it.

const HEADER = 18;
const FOOTER = 8;

/** Whether a file that starts with these bytes is blocked gzip. */
export const isBlocked = (b) => b.length >= HEADER && b[0] === 0x1f && b[1] === 0x8b && b[2] === 8 && b[3] === 4
  && b[10] === 6 && b[11] === 0 && b[12] === 66 && b[13] === 67 && b[14] === 2 && b[15] === 0;

async function inflated(packed) {
  const stream = new Blob([packed]).stream().pipeThrough(new DecompressionStream('deflate-raw'));
  return new Uint8Array(await new Response(stream).arrayBuffer());
}

/**
 * The unpacked bytes of a blocked gzip blob, block after block, starting
 * with the block at byte `from` of the blob.
 */
export function blockedStream(blob, from = 0) {
  let at = from;
  // A stretch of the blob that was read: blocks are small, reads are not.
  let stretch = new Uint8Array(0);
  let stretchAt = from;
  const bytes = async (start, length) => {
    if (start < stretchAt || start + length > stretchAt + stretch.length) {
      stretch = new Uint8Array(await blob.slice(start, start + Math.max(length, 1 << 20)).arrayBuffer());
      stretchAt = start;
    }
    return stretch.subarray(start - stretchAt, start - stretchAt + length);
  };
  return new ReadableStream({
    async pull(controller) {
      for (;;) {
        if (at >= blob.size) {
          controller.close();
          return;
        }
        const head = await bytes(at, Math.min(HEADER, blob.size - at));
        if (!isBlocked(head)) {
          controller.error(new Error('The file is not complete blocked gzip.'));
          return;
        }
        const size = (head[16] | (head[17] << 8)) + 1;
        const block = await bytes(at, size);
        at += size;
        const text = await inflated(block.subarray(HEADER, size - FOOTER));
        if (text.length > 0) {
          controller.enqueue(text);
          return;
        }
      }
    },
  });
}

/**
 * The index of a blocked gzip file (`.gzi`): where every block starts,
 * `[{ inFile, inText }, …]`, the first at 0 and 0.
 */
export function readIndex(buffer) {
  const view = new DataView(buffer);
  const count = Number(view.getBigUint64(0, true));
  const starts = [{ inFile: 0, inText: 0 }];
  for (let i = 0; i < count; i += 1) {
    starts.push({ inFile: Number(view.getBigUint64(8 + 16 * i, true)), inText: Number(view.getBigUint64(16 + 16 * i, true)) });
  }
  return starts;
}

/** The block that holds byte `inText` of the unpacked text. */
export function blockAt(starts, inText) {
  let [low, high] = [0, starts.length - 1];
  while (low < high) {
    const middle = Math.ceil((low + high) / 2);
    if (starts[middle].inText <= inText) low = middle;
    else high = middle - 1;
  }
  return starts[low];
}
