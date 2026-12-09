// The analyses kept in this browser: every result put on display is
// kept, with the limit and the final table as they were left, and can be
// opened again from the start page or deleted.

import { isIncluded } from './choice.js?v=BUILD';
import { $, confirming, el, plural } from './dom.js?v=BUILD';
import { Kept, newId, storedFolder } from './kept.js?v=BUILD';
import { display } from './results.js?v=BUILD';
import { on, show, state } from './state.js?v=BUILD';
import { VERDICTS } from './words.js?v=BUILD';

const FASTA = 'input.fasta';

let kept = null; // the storage; null where the browser offers none
const current = { id: null, created: 0 };
let pending = null;

/** The analysis on display, described for the list and for opening it
 *  again as it was left. */
function described() {
  const verdicts = {};
  for (const allele of state.alleles) verdicts[allele.verdict] = (verdicts[allele.verdict] || 0) + 1;
  return {
    name: state.prefix,
    created: current.created,
    version: $('version').textContent,
    marker: state.marker,
    job: state.job,
    limit: state.limit,
    choice: Object.fromEntries(state.choice),
    alleles: state.alleles.length,
    included: state.alleles.filter(isIncluded).length,
    verdicts,
    warnings: state.run.warnings,
    summary: state.run.summary,
  };
}

function note(text, failed = false) {
  const box = $('kept-note');
  box.hidden = !text;
  box.textContent = text;
  box.classList.toggle('failed', failed);
  box.title = failed ? '' : 'This analysis is kept in this browser, on this computer, and is listed on the start page. Nothing is uploaded.';
}

async function keep(files = null) {
  if (!kept || !current.id) return;
  try {
    await kept.save(current.id, described(), files);
    note('Kept in this browser');
  } catch (error) {
    note(`Not kept: ${error.name === 'QuotaExceededError' ? 'the storage of this browser is full' : error.message}`, true);
  }
}

/** What was set changed: keep it, once things are quiet. */
function keepSoon() {
  clearTimeout(pending);
  pending = setTimeout(keepNow, 500);
}

/** Keep at once what was waiting to be kept. */
async function keepNow() {
  if (!pending) return;
  clearTimeout(pending);
  pending = null;
  await keep();
}

async function open(id) {
  const found = await kept.open(id);
  if (!found) {
    await kept.remove(id);
    return renderKept();
  }
  const { about, files } = found;
  state.prefix = about.name;
  state.fasta = files[FASTA] ?? null;
  state.job = about.job || null;
  delete files[FASTA];
  return display(files, about.warnings || [], about.summary || [], { id, created: about.created, limit: about.limit, marker: about.marker, choice: about.choice || {} });
}

const when = (time) => new Date(time).toLocaleString(undefined, { dateStyle: 'medium', timeStyle: 'short' });

const megabytes = (bytes) => (bytes >= 1e6 ? `${(bytes / 1e6).toFixed(1)} MB` : `${Math.max(1, Math.round(bytes / 1e3))} kB`);

/** The verdicts of an analysis as one bar. */
function verdictBar(about) {
  const parts = Object.keys(VERDICTS).filter((verdict) => about.verdicts?.[verdict]);
  return el('span', { class: 'kept-bar', role: 'img', 'aria-label': parts.map((verdict) => `${about.verdicts[verdict]} ${VERDICTS[verdict].label.toLowerCase()}`).join(', ') },
    parts.map((verdict) => el('i', { class: `v-${verdict}`, style: `flex:${about.verdicts[verdict]}`, title: `${about.verdicts[verdict]} ${VERDICTS[verdict].label.toLowerCase()}` })));
}

/** The list of the start page. */
async function renderKept() {
  if (!kept) return;
  const list = await kept.list();
  $('kept').hidden = !list.length;
  $('kept-list').replaceChildren(...list.map((about) => {
    const remove = confirming(el('button', { type: 'button', class: 'link danger', text: 'Delete', 'aria-label': `Delete the analysis of ${about.name}` }), 'Delete for good?', async () => {
      await kept.remove(about.id);
      renderKept();
    });
    return el('li', { class: 'kept-item' },
      el('button', { type: 'button', class: 'kept-open', onclick: () => open(about.id) },
        el('b', { text: about.name }),
        verdictBar(about),
        el('small', { text: `${plural(about.alleles, 'allele')}, ${about.included} in the final table · ${when(about.updated)}` })),
      el('small', { class: 'muted', text: megabytes(about.bytes || 0) }),
      remove);
  }));
  $('kept-about').textContent = list.length ? 'Kept in this browser, on this computer.' : '';
}

export async function wireAnalyses() {
  const folder = await storedFolder();
  if (!folder) return;
  kept = new Kept(folder);
  $('delete-analysis').hidden = false;
  confirming($('delete-analysis'), 'Delete for good?', async () => {
    clearTimeout(pending);
    pending = null;
    await kept.remove(current.id);
    current.id = null;
    show('start');
  });
  // Results on display: new ones are kept with their files, opened ones
  // stay the analysis they were.
  on('results', (saved) => {
    clearTimeout(pending);
    pending = null;
    if (saved) {
      Object.assign(current, { id: saved.id, created: saved.created });
      return note('Kept in this browser');
    }
    Object.assign(current, { id: newId(), created: Date.now() });
    return keep({ ...state.run.files, ...(state.fasta ? { [FASTA]: state.fasta } : {}) });
  });
  on('verdicts', keepSoon);
  on('choice', keepSoon);
  on('section', async (section) => {
    if (section !== 'start') return;
    await keepNow();
    renderKept();
  });
  renderKept();
}
