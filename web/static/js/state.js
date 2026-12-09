// What is on display, and a channel on which modules say what changed.

import { $ } from './dom.js?v=BUILD';

// What the page holds: the tables of the run on display and the choices
// made about them. `run` is the run as the program left it (its files,
// warnings and summary); `files` follows the limit. `fasta` is the
// sequences the run was given, where the page has them. `choice` holds
// the alleles put into or taken out of the final table by hand. `job` is
// what the run was asked, where the page knows it: it can then be run
// again with something changed.
export const state = {
  limit: 10, prefix: 'igpop', marker: '_S', build: '', fasta: null, job: null,
  run: { files: {}, warnings: [], summary: [] }, files: {},
  alleles: [], variants: new Map(), alignments: new Map(), genes: new Map(), reference: new Map(),
  verdict: '', doubt: new Set(), choice: new Map(),
};

export function show(section) {
  for (const id of ['start', 'check', 'progress', 'error', 'results']) $(id).hidden = id !== section;
  // The results are tables: they take the width the screen has.
  $('results').closest('main').classList.toggle('wide', section === 'results');
  // The steps of a run, with the present one marked.
  const order = ['start', 'check', 'progress', 'results'];
  $('stages').hidden = !order.includes(section) || section === 'start';
  for (const item of $('stages').children) {
    const at = order.indexOf(item.dataset.step) - order.indexOf(section);
    item.className = at < 0 ? 'done' : at === 0 ? 'now' : '';
    if (at === 0) item.setAttribute('aria-current', 'step'); else item.removeAttribute('aria-current');
  }
  emit('section', section);
}

export function fail(message) {
  $('error-text').textContent = message;
  show('error');
  $('error').querySelector('button').focus();
}

// Candidates are named by the marker, as in the command-line program.
export const isCandidate = (allele) => allele.allele_name.includes(state.marker);

// A module that changes something others show says so here, instead of
// calling them: 'section' (the part of the page on display changed),
// 'results' (results were put on display), 'verdicts' (the verdicts were
// worked out again with another limit), 'choice' (alleles were put into
// or taken out of the final table).
const listeners = {};
export function on(event, handler) {
  (listeners[event] ||= []).push(handler);
}
export function emit(event, ...args) {
  for (const handler of listeners[event] || []) handler(...args);
}
