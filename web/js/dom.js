// Small helpers for building the page.

/**
 * An element: `h('button', { class: 'quiet', onclick: f }, 'Add files')`.
 * Attributes named `on…` are listeners; `null`, `undefined` and `false`
 * attributes and children are left out.
 */
export function h(tag, attributes = {}, ...children) {
  const svg = SVG_TAGS.has(tag);
  const element = svg ? document.createElementNS('http://www.w3.org/2000/svg', tag) : document.createElement(tag);
  for (const [name, value] of Object.entries(attributes ?? {})) {
    if (value === null || value === undefined || value === false) continue;
    if (name.startsWith('on')) element.addEventListener(name.slice(2), value);
    else if (name === 'class') element.setAttribute('class', value);
    // Through the style of the element, not as an attribute: the policy of
    // the page (Content-Security-Policy in index.html) refuses styles
    // written into attributes, also on SVG.
    else if (name === 'style') element.style.cssText = value;
    else if (name in element && !svg && name !== 'list' && name !== 'form') element[name] = value;
    else element.setAttribute(name, value === true ? '' : value);
  }
  add(element, children);
  return element;
}

const SVG_TAGS = new Set(['svg', 'g', 'circle', 'rect', 'path', 'text', 'line', 'title', 'defs', 'linearGradient', 'pattern', 'stop', 'polygon']);

function add(element, children) {
  for (const child of children) {
    if (child === null || child === undefined || child === false) continue;
    if (Array.isArray(child)) add(element, child);
    else element.append(child instanceof Node ? child : document.createTextNode(String(child)));
  }
}

/** Replace what an element holds. */
export function fill(element, ...children) {
  element.replaceChildren();
  add(element, children);
  return element;
}

/** Text in which `words between backticks` are set as code. */
export function rich(text) {
  return String(text ?? '').split('`').map((piece, i) => (i % 2 === 1 ? h('code', {}, piece) : piece));
}

export const byId = (id) => document.getElementById(id);

/** The floating note shown beside what the pointer is on. */
export const tip = {
  show(target, ...content) {
    const box = byId('tip');
    fill(box, ...content);
    // A long explanation gets a wider note, so that it does not become a tall column.
    box.classList.toggle('wide', box.textContent.length > 240);
    box.hidden = false;
    const at = target.getBoundingClientRect();
    const size = box.getBoundingClientRect();
    let left = at.left + at.width / 2 - size.width / 2;
    left = Math.max(8, Math.min(left, window.innerWidth - size.width - 8));
    let top = at.top - size.height - 8;
    if (top < 8) top = at.bottom + 8;
    box.style.left = `${left + window.scrollX}px`;
    box.style.top = `${top + window.scrollY}px`;
  },
  hide() {
    byId('tip').hidden = true;
  },
  /** Show `content()` while the pointer or the focus is on `element`. */
  on(element, content) {
    const show = () => tip.show(element, content());
    element.addEventListener('pointerenter', show);
    element.addEventListener('focus', show);
    element.addEventListener('pointerleave', tip.hide);
    element.addEventListener('blur', tip.hide);
    return element;
  },
};
