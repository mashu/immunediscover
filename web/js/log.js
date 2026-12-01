// What the program writes while it runs, as lines for the page.
//
// The program writes for a terminal: colours as escape codes, and a line
// of progress that it draws again and again by going back to the start of
// the line. `Screen` keeps the lines such a terminal would show.

const STYLES = { 1: 'bold', 2: 'faint', 31: 'red', 32: 'green', 33: 'yellow', 34: 'blue', 35: 'magenta', 36: 'cyan' };

export class Screen {
  constructor() {
    /** Finished lines; each a list of `{ text, style }` pieces. */
    this.lines = [];
    /** The line being written. */
    this.current = [];
    this.style = new Set();
    this.pending = '';
  }

  /** Add text the program wrote. Returns whether anything changed. */
  write(text) {
    text = this.pending + text;
    this.pending = '';
    let at = 0;
    const add = (piece) => {
      if (piece === '') return;
      const style = [...this.style].sort().join(' ');
      const last = this.current[this.current.length - 1];
      if (last && last.style === style) last.text += piece;
      else this.current.push({ text: piece, style });
    };
    while (at < text.length) {
      const next = text.slice(at).search(/[\n\r\x1b]/);
      if (next < 0) {
        add(text.slice(at));
        break;
      }
      add(text.slice(at, at + next));
      at += next;
      const mark = text[at];
      if (mark === '\n') {
        this.lines.push(this.current);
        this.current = [];
        at += 1;
      } else if (mark === '\r') {
        // Back to the start of the line: what follows replaces it. A
        // line end right after it is an ordinary line end.
        if (text[at + 1] !== '\n') this.current = [];
        at += 1;
      } else {
        const code = /^\x1b\[([0-9;]*)([A-Za-z])/.exec(text.slice(at));
        if (!code) {
          // The rest of the escape code has not arrived yet.
          if (text.length - at < 16) {
            this.pending = text.slice(at);
            break;
          }
          at += 1;
          continue;
        }
        if (code[2] === 'm') {
          for (const number of (code[1] || '0').split(';').map(Number)) {
            if (number === 0) this.style.clear();
            else if (number === 22) {
              this.style.delete('bold');
              this.style.delete('faint');
            } else if (number === 39) {
              for (const name of Object.values(STYLES)) if (name !== 'bold' && name !== 'faint') this.style.delete(name);
            } else if (STYLES[number]) this.style.add(STYLES[number]);
          }
        }
        at += code[0].length;
      }
    }
    return true;
  }

  /** All lines, the unfinished one included when it has text. */
  all() {
    return this.current.length > 0 ? [...this.lines, this.current] : this.lines;
  }

  /** The text without styles. */
  plain() {
    return this.all().map((line) => line.map((piece) => piece.text).join('')).join('\n');
  }
}
