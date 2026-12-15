// Finding where the genes of the file lie, by their sequence: the search
// of the analysis module (igpop::search), and the choices it leaves to
// the user.

import { $, el, hint, plural } from './dom.js?v=BUILD';
import { post } from './engine.js?v=BUILD';
import { askCheck, currentFasta, keepNames, names } from './names.js?v=BUILD';

let asked = 0;
/** What the page shows while a search runs: its last lines of progress. */
export const searching = { busy: false, lines: [], error: '' };

const key = (gene) => gene.replace(/\//g, '').toUpperCase();
const where = (p) => `${p.contig}:${p.start.toLocaleString('en')}–${p.end.toLocaleString('en')} (${p.strand})`;
const differences = (n) => `${n} ${n === 1 ? 'difference' : 'differences'}`;

const OUTCOME = {
  placed: { name: 'placed', help: 'One place fits clearly best, and a match this good is not expected by chance in the locus.' },
  choose: { name: 'to choose', help: 'Two or more places fit about equally well (within 2% of the length of the gene): a duplicated gene, or a gene whose copies differ at a few bases. Choose the place you mean.' },
  ask: { name: 'to give', help: 'The gene is so short, or matches in so many places, that a match as good would be expected by chance. Its place cannot be told from its sequence: choose one of the places shown or give it.' },
  not_found: { name: 'not found', help: 'Nothing in the locus resembles the gene closely: the closest place differs at more than 5% of its bases. The gene is probably not on this build; you can still give a place.' },
};

/** Ask the analysis module to find the genes of the file; `then` is
 *  called with every change of the search's state. */
export function findGenes(then) {
  if (!names.pending) return;
  asked += 1;
  Object.assign(searching, { busy: true, lines: [], error: '', then });
  post({ type: 'locate', id: asked, fasta: currentFasta(), name: names.pending.name, build: $('opt-build').value });
  then();
}

export function locateLog(message) {
  if (message.id !== asked) return;
  searching.lines = [...searching.lines.slice(-3), message.message];
  if (searching.then) searching.then();
}

export function locateFailed(message) {
  if (message.id !== asked) return;
  Object.assign(searching, { busy: false, error: message.message });
  if (searching.then) searching.then();
}

/** The answer of the search: its places become the gene list. */
export function located(message) {
  if (message.id !== asked) return;
  searching.busy = false;
  names.found = message.located;
  names.chosen = {};
  names.source = 'search';
  applyFound();
  if (searching.then) searching.then();
}

/** The gene list the search gives: the genes it placed, and the places the
 *  user chose for the others. */
export function applyFound() {
  if (!names.found) return;
  const { build, found } = names.found;
  const rows = [];
  const origin = {};
  for (const f of found) {
    const place = f.outcome === 'placed' ? f.places[0] : names.chosen[f.gene];
    if (!place) continue;
    rows.push({ gene: f.gene, build, contig: place.contig, start: place.start, end: place.end, strand: place.strand });
    origin[f.gene] = f.outcome === 'placed' ? 'found' : 'chosen';
  }
  names.rows = rows;
  names.origin = origin;
  keepNames();
  askCheck();
}

const open = () => (names.found ? names.found.found.filter((f) => f.outcome !== 'placed') : []);

/** How many genes still wait for a place. */
export const waiting = () => open().filter((f) => !names.chosen[f.gene]).length;

function choose(gene, place) {
  if (place) names.chosen[gene] = place;
  else delete names.chosen[gene];
  applyFound();
  if (searching.then) searching.then();
}

/** A place typed by the user: `chr7:142349151-142349664`, with a strand. */
function typedPlace(text, strand) {
  const m = text.replace(/[\s,]/g, '').match(/^(?:chr)?([0-9XYMT]+):(\d+)[-–](\d+)$/i);
  if (!m || Number(m[3]) < Number(m[2])) return null;
  return { contig: `chr${m[1].toUpperCase()}`, start: Number(m[2]), end: Number(m[3]), strand, differences: null, typed: true };
}

/** The places of one gene to pick from, and a field for another place. */
function picker(f) {
  const chosen = names.chosen[f.gene];
  const same = (p) => chosen && p.contig === chosen.contig && p.start === chosen.start && p.end === chosen.end;
  const name = `place-${f.gene}`;
  const options = f.places.map((p) => el('label', { class: 'place-option' },
    el('input', { type: 'radio', name, checked: same(p), onchange: () => choose(f.gene, p) }),
    el('span', { class: 'place-where', text: where(p) }),
    el('span', { class: 'muted', text: ` ${differences(p.differences)}` }),
    p.known ? el('span', { class: `place-known${key(p.known) === key(f.gene) ? ' same' : ''}`, text: ` GENCODE: ${p.known}` }) : null));
  const typed = el('input', { type: 'text', size: 26, placeholder: 'chr7:142349151-142349664', spellcheck: 'false', 'aria-label': `Another place for ${f.gene}`, value: chosen && chosen.typed ? `${chosen.contig}:${chosen.start}-${chosen.end}` : '' });
  const strand = el('select', { 'aria-label': `Strand of the place for ${f.gene}` }, el('option', { value: '-', text: '−' }), el('option', { value: '+', text: '+' }), el('option', { value: '.', text: 'either' }));
  if (chosen && chosen.typed) strand.value = chosen.strand;
  const problem = el('span', { class: 'check-note warn', role: 'alert' });
  const own = el('form', { class: 'place-own', onsubmit: (event) => {
    event.preventDefault();
    const place = typedPlace(typed.value, strand.value);
    if (!place) {
      problem.textContent = ' Write the place as chromosome:first-last, for example chr7:142349151-142349664.';
      return;
    }
    choose(f.gene, place);
  } }, typed, ' ', strand, ' ', el('button', { type: 'submit', class: 'ghost', text: 'Use' }), problem);
  return el('div', { class: 'place-picker', role: 'radiogroup', 'aria-label': `Places for ${f.gene}` },
    options,
    f.more ? el('p', { class: 'muted', text: `… and ${plural(f.more, 'more place')} that fit as well, not listed.` }) : null,
    el('div', { class: 'place-links' },
      el('details', { class: 'place-other', open: Boolean(chosen && chosen.typed) }, el('summary', { text: 'another place' }), own),
      chosen ? el('button', { type: 'button', class: 'link', text: 'leave without a place', onclick: () => choose(f.gene, null) }) : null));
}

/** The result of the search: a count by outcome, the genes that wait for
 *  a choice with their places, and the placed genes in a fold. */
export function renderFound() {
  if (searching.busy) {
    return el('div', { class: 'found found-busy', 'aria-live': 'polite' },
      el('p', {}, el('b', { text: 'Finding your genes by sequence… ' }), el('span', { class: 'muted', text: 'the loci of your genes are downloaded once and searched in this browser.' })),
      el('pre', { class: 'found-log', text: searching.lines.join('\n') }));
  }
  if (searching.error) return el('p', { class: 'check-error', role: 'alert', text: `The search failed: ${searching.error}` });
  if (names.source !== 'search' || !names.found) return null;
  const { found } = names.found;
  const of = (outcome) => found.filter((f) => f.outcome === outcome);
  const pending = open();
  const suggestable = pending.filter((f) => !names.chosen[f.gene] && f.places.some((p) => p.known && key(p.known) === key(f.gene)));
  const tally = ['placed', 'choose', 'ask', 'not_found'].filter((o) => of(o).length)
    .map((o) => el('span', { class: `found-tally o-${o}`, title: OUTCOME[o].help }, el('b', { text: String(of(o).length) }), ` ${OUTCOME[o].name}`));
  const row = (f) => el('tr', { class: `o-${f.outcome}${names.chosen[f.gene] ? ' done' : ''}` },
    el('th', { scope: 'row' }, f.gene, el('small', { class: 'muted', text: ` ${plural(f.alleles, 'sequence')}, ${f.length} bases` })),
    el('td', {}, el('span', { class: `found-outcome o-${f.outcome}`, text: names.chosen[f.gene] ? 'chosen' : OUTCOME[f.outcome].name }), ' ',
      hint(`Why ${f.gene} is ${OUTCOME[f.outcome].name}`, el('span', { class: 'help-text' }, el('span', { text: `${f.why[0].toUpperCase()}${f.why.slice(1)}.` }), el('span', { text: OUTCOME[f.outcome].help })))),
    el('td', {}, picker(f)));
  return el('div', { class: 'found' },
    el('p', { class: 'found-tallies' }, `${plural(found.length, 'gene')}: `, tally),
    pending.length ? el('p', { class: 'found-ask' }, waiting()
      ? `${plural(waiting(), 'gene')} still ${waiting() === 1 ? 'waits' : 'wait'} for a place; until then ${waiting() === 1 ? 'its alleles are' : 'their alleles are'} reported as not placed.`
      : 'Every gene has a place.',
    suggestable.length ? [' ', el('button', { type: 'button', class: 'ghost', text: `Take the place GENCODE gives each name (${suggestable.length})`, onclick: () => {
      for (const f of suggestable) names.chosen[f.gene] = f.places.find((p) => p.known && key(p.known) === key(f.gene));
      applyFound();
      if (searching.then) searching.then();
    } }), ' ', hint('What this does', el('span', { class: 'help-text' }, el('span', { text: 'For each gene still to choose, picks the place that GENCODE names after the gene, where there is one among its places. Check the choices below: GENCODE follows the reference genome, which can differ from the people your alleles come from.' })))] : null) : null,
    pending.length ? el('div', { class: 'scroll' }, el('table', { class: 'found-table' },
      el('thead', {}, el('tr', {}, ...['Gene', 'Search', 'Place'].map((h) => el('th', { scope: 'col', text: h })))),
      el('tbody', {}, pending.map(row)))) : null,
    of('placed').length ? el('details', { class: 'fold' }, el('summary', { text: `${plural(of('placed').length, 'gene')} placed by sequence` }),
      el('div', { class: 'scroll' }, el('table', { class: 'found-table placed' },
        el('thead', {}, el('tr', {}, ...['Gene', 'Place', 'Differences', 'GENCODE there'].map((h) => el('th', { scope: 'col', text: h })))),
        el('tbody', {}, of('placed').map((f) => el('tr', {},
          el('th', { scope: 'row', text: f.gene }),
          el('td', { class: 'place-where', text: where(f.places[0]) }),
          el('td', { class: 'num', text: String(f.places[0].differences) }),
          el('td', { class: f.places[0].known && key(f.places[0].known) !== key(f.gene) ? 'map-missing' : '', text: f.places[0].known || '—' }))))))) : null);
}
