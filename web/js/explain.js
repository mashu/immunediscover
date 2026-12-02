// Words of the page that explain themselves: a note opens while the
// pointer or the focus is on them. For what a heading, a figure or a
// mark means when its name alone does not say it.

import { h, tip } from './dom.js';

const FOCUSABLE = new Set(['BUTTON', 'A', 'INPUT', 'SELECT', 'LABEL', 'SUMMARY']);

/**
 * Give an element its explanation. `text` is a sentence or two, or a
 * function that returns them when the note opens; `title` an optional
 * first line in bold. Returns the element.
 */
export function explained(element, text, title = null) {
  if (!text) return element;
  element.classList.add('explained');
  if (!FOCUSABLE.has(element.tagName) && !element.hasAttribute('tabindex')) element.setAttribute('tabindex', '0');
  return tip.on(element, () => [title ? h('strong', {}, title) : null, h('span', {}, typeof text === 'function' ? text() : text)]);
}

/** A heading of a table column with its explanation. */
export const th = (label, text, attributes = {}) => explained(h('th', attributes, label), text);
