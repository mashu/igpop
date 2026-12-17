// The results page: the counts, the filters and the alleles, gene by gene.

import { alignmentPanel } from './alignment.js?v=BUILD';
import { byHand, followVerdicts, isIncluded, selectionFiles, setIncluded } from './choice.js?v=BUILD';
import { $, download, el, hint, plural, selectTab } from './dom.js?v=BUILD';
import { haplotypePanel } from './haplotype.js?v=BUILD';
import { CONFIRM, RUN_LIMIT, applyLimit, rememberVerdicts, renderLimit } from './limit.js?v=BUILD';
import { renderData, renderFiles, renderMethod } from './pages.js?v=BUILD';
import { fittingGene, loadPlacement, otherGene, otherWords, placementOf, showPair } from './placement.js?v=BUILD';
import { loadPopulations } from './populations.js?v=BUILD';
import { alleleTable, gridLegend, loadPositions, positionsSummary, referenceWords } from './positions.js?v=BUILD';
import { renderReport } from './report.js?v=BUILD';
import { emit, isCandidate, on, show, state } from './state.js?v=BUILD';
import { distances, tree, twoGroups } from './tree.js?v=BUILD';
import { given, number, parseAlignments, parseTSV } from './tsv.js?v=BUILD';
import { changeWords, detailSection, scoreWords, variantTable } from './variants.js?v=BUILD';
import { HAPLOTYPES, PLACEMENTS, ROUTES, VERDICTS, badge, chips, idWords, scoreText } from './words.js?v=BUILD';

/** Put results on display. `saved` is given for an analysis that was
 *  kept: what it is called in the store, and how it was left (the limit,
 *  the candidate marker, the alleles decided by hand). */
export function display(files, warnings, summary = [], saved = null) {
  state.run = { files: { ...files }, warnings: warnings || [], summary };
  state.files = files;
  state.alleles = parseTSV(files['alleles.tsv']);
  state.placements = null;
  state.calibration = null;
  state.model = undefined;
  // The build most alleles were judged on is the build of the run.
  const builds = new Map();
  for (const a of state.alleles) if (given(a.build)) builds.set(a.build, (builds.get(a.build) || 0) + 1);
  state.build = [...builds].sort((x, y) => y[1] - x[1]).map(([build]) => build)[0] || '';
  state.variants = new Map();
  for (const row of files['variants.tsv'] ? parseTSV(files['variants.tsv']) : []) {
    if (!state.variants.has(row.allele_name)) state.variants.set(row.allele_name, []);
    state.variants.get(row.allele_name).push(row);
  }
  loadPopulations(files);
  loadPositions(files);
  loadPlacement(files);
  state.alignments = parseAlignments(files['alignments.txt']);
  rememberVerdicts(files);
  state.verdict = '';
  state.doubt.clear();
  opened.clear();
  state.marker = saved ? saved.marker : $('opt-marker').value || '_S';
  state.choice = new Map(Object.entries(saved ? saved.choice : {}));
  if (saved && saved.limit !== RUN_LIMIT) applyLimit(saved.limit);

  const candidates = state.alleles.filter(isCandidate).length;
  $('results-title').textContent = `Results for ${state.prefix}`;
  const traffic = summary.find((line) => line.includes("browser's store"));
  $('results-sub').textContent = `${state.alleles.length} alleles: ${candidates} candidates and ${state.alleles.length - candidates} trusted alleles.${traffic ? ` ${traffic}.` : ''}`;
  renderTiles();
  renderWarnings(warnings);
  renderFilters();
  renderLimit();
  renderAlleles();
  renderData();
  renderMethod();
  renderReport();
  renderFiles();
  selectTab('tab-alleles');
  show('results');
  emit('results', saved);
  $('results-title').focus();
}

/** The weakest score of an allele as a number on a continuous colour
 *  scale: from the colour of "needs confirmation" at 0.01 through grey at 1
 *  to the colour of "supported" at 100. */
function scorePill(allele) {
  if (!given(allele.min_score)) return null;
  const score = Number(allele.min_score);
  const t = Math.max(-1, Math.min(1, Math.log10(score) / 2));
  const tone = `color-mix(in srgb, var(${t >= 0 ? '--supported' : '--confirm'}) ${Math.round(100 * Math.abs(t))}%, var(--grey))`;
  return el('span', { class: 'score-pill', style: `--tone:${tone}`, title: `Weakest score among the bases this allele is judged by: ${scoreText(score)} (${scoreWords(score)}). These are its differences from the reference and the reference bases it has where another allele of its gene differs. An allele is only as well supported by frequency as its weakest base.` },
    el('i', { 'aria-hidden': 'true' }), `score ${scoreText(score)}`);
}

export function renderTiles() {
  const tiles = $('tiles');
  tiles.replaceChildren();
  const total = state.alleles.length;
  for (const [verdict, info] of Object.entries(VERDICTS)) {
    const rows = state.alleles.filter((a) => a.verdict === verdict);
    if (!rows.length && state.verdict !== verdict) continue;
    const candidates = rows.filter(isCandidate).length;
    tiles.append(el('button', {
      type: 'button', class: `tile v-${verdict}`, 'aria-pressed': String(state.verdict === verdict), 'data-verdict': verdict, title: info.help,
      onclick: (event) => {
        state.verdict = state.verdict === verdict ? '' : verdict;
        for (const tile of tiles.children) tile.setAttribute('aria-pressed', String(tile.dataset.verdict === state.verdict));
        renderAlleles();
        event.currentTarget.blur();
      },
    },
    el('span', { class: 'tile-count', text: rows.length }),
    el('span', { class: 'tile-label' }, el('i', { 'aria-hidden': 'true', text: info.icon }), info.label),
    el('span', { class: 'tile-sub', text: `${candidates} candidates · ${rows.length - candidates} trusted` }),
    el('span', { class: 'tile-bar', style: `--share:${total ? (100 * rows.length) / total : 0}%` })));
  }
}

function renderWarnings(warnings) {
  const box = $('warnings');
  box.replaceChildren();
  if (!warnings || !warnings.length) return;
  box.append(el('details', { class: 'notice' },
    el('summary', { text: `${warnings.length} thing${warnings.length > 1 ? 's' : ''} to know about this run` }),
    el('ul', {}, warnings.map((w) => {
      // The warning about placement leads to the alleles it is about.
      const unclean = /not placed cleanly/.test(w) ? Object.keys(PLACEMENTS).filter((p) => p !== 'ok' && state.alleles.some((a) => a.locus_status === p)) : [];
      return el('li', {}, w.replace(/`/g, '').replace('; see section 3.', '.'),
        unclean.flatMap((p) => [' ', el('button', { type: 'button', class: 'link', text: `Show: ${PLACEMENTS[p].label.toLowerCase()}`, onclick: () => showPlacement(p) })]));
    }))));
}

function renderFilters() {
  const genes = [...new Set(state.alleles.map((a) => a.gene))].sort((a, b) => a.localeCompare(b, 'en', { numeric: true }));
  $('f-gene').replaceChildren(el('option', { value: '', text: 'all genes' }), ...genes.map((g) => el('option', { value: g, text: g })));
  const statuses = [...new Set(state.alleles.map((a) => a.hap_status))].filter((s) => HAPLOTYPES[s]);
  $('f-hap').replaceChildren(el('option', { value: '', text: 'any' }), ...statuses.map((s) => el('option', { value: s, text: HAPLOTYPES[s].label })));
  const places = Object.keys(PLACEMENTS).filter((p) => state.alleles.some((a) => a.locus_status === p));
  $('f-place').replaceChildren(el('option', { value: '', text: 'any' }),
    ...places.map((p) => el('option', { value: p, text: `${PLACEMENTS[p].label} (${state.alleles.filter((a) => a.locus_status === p).length})` })));
  for (const id of ['f-search', 'f-kind', 'f-incl', 'f-order']) $(id).value = '';
}

/** Show the alleles with one kind of placement, in the allele list. */
function showPlacement(status) {
  state.verdict = '';
  renderTiles();
  for (const id of ['f-search', 'f-gene', 'f-kind', 'f-hap', 'f-incl']) $(id).value = '';
  $('f-place').value = status;
  $('fold-filters').open = true;
  selectTab('tab-alleles');
  renderAlleles();
  $('f-place').scrollIntoView({ block: 'center', behavior: 'smooth' });
}

/** What the folded controls are set to, so that nothing set is hidden. */
function renderFolds() {
  const active = ['f-kind', 'f-hap', 'f-place', 'f-incl'].filter((id) => $(id).value).length;
  $('fold-filters-state').textContent = active ? `: ${active} set` : '';
  $('fold-reading-state').textContent = `: supported from a score of ${state.limit}`;
}

/** How many differences of an allele are not supported by themselves,
 *  as the group it falls in: 0 to 4, or 5 for five and more. Alleles
 *  without differences or without a place have none. */
const DOUBT_GROUPS = ['0', '1', '2', '3', '4', '5 or more'];

function doubtOf(allele) {
  const variants = state.variants.get(allele.allele_name) || [];
  if (!variants.length) return -1;
  return Math.min(5, variants.filter((v) => v.verdict !== 'supported').length);
}

/** The alleles by their number of unsupported differences: one bar per
 *  number, split by verdict. A bar is a switch that filters the list. */
function renderDoubt() {
  const shown = ['supported', 'inconclusive', 'needs_confirmation', 'not_assessed'];
  const counts = DOUBT_GROUPS.map(() => Object.fromEntries(shown.map((verdict) => [verdict, 0])));
  for (const allele of state.alleles) {
    const group = doubtOf(allele);
    if (group >= 0 && shown.includes(allele.verdict)) counts[group][allele.verdict] += 1;
  }
  const totals = counts.map((c) => shown.reduce((sum, verdict) => sum + c[verdict], 0));
  const most = Math.max(1, ...totals);
  const all = totals.reduce((sum, n) => sum + n, 0);
  $('doubt-panel').hidden = !all;
  for (const group of [...state.doubt]) if (!totals[group]) state.doubt.delete(group);
  $('doubt-state').textContent = state.doubt.size ? `: showing ${[...state.doubt].sort().map((g) => DOUBT_GROUPS[g]).join(', ')}` : '';
  const bars = DOUBT_GROUPS.map((name, group) => {
    const parts = shown.filter((verdict) => counts[group][verdict]).map((verdict) => `${counts[group][verdict]} ${VERDICTS[verdict].label.toLowerCase()}`);
    const button = el('button', { type: 'button', class: 'doubt-bar', 'aria-pressed': String(state.doubt.has(group)), disabled: totals[group] ? null : '',
      title: totals[group] ? parts.join(', ') : 'no allele',
      'aria-label': `${plural(totals[group], 'allele')} with ${name} unsupported ${group === 1 ? 'difference' : 'differences'}${parts.length ? `: ${parts.join(', ')}` : ''}. Show only these.` },
    el('span', { class: 'doubt-count', text: String(totals[group]) }),
    el('span', { class: 'doubt-stack', style: `height:${(100 * totals[group]) / most}%` },
      shown.filter((verdict) => counts[group][verdict]).reverse().map((verdict) => el('i', { class: `v-${verdict}`, style: `flex:${counts[group][verdict]}` }))),
    el('span', { class: 'doubt-name', text: name }));
    button.addEventListener('click', () => {
      if (state.doubt.has(group)) state.doubt.delete(group); else state.doubt.add(group);
      renderAlleles();
    });
    return button;
  });
  $('doubt').replaceChildren(
    el('p', { class: 'legend' },
      ...shown.filter((verdict) => counts.some((c) => c[verdict])).map((verdict) => el('span', { class: 'key' }, el('i', { class: `swatch v-${verdict}` }), ` ${VERDICTS[verdict].label.toLowerCase()}`)),
      hint('How to read this', el('span', { class: 'help-text' },
        el('span', { text: `Each bar counts the alleles with that many differences that are not supported by themselves at the current limit (${state.limit}). The colours are the verdicts of the alleles.` }),
        el('span', { text: 'An allele with one unsupported difference can still be supported, when it has two or more differences and its exact sequence was found on phased chromosomes of at least two people.' }),
        el('span', { text: 'Select one or more bars to show only those alleles in the list below; select a bar again to release it. The buttons above the list then put the alleles shown into the final table or take them out.' })))),
    el('div', { class: 'doubt-chart', role: 'group', 'aria-label': 'Alleles by number of unsupported differences' }, bars),
    el('p', { class: 'doubt-axis muted', text: 'unsupported differences in the allele' }),
    state.doubt.size ? el('button', { type: 'button', class: 'link', text: 'Show all again', onclick: () => { state.doubt.clear(); renderAlleles(); } }) : '');
}

function visibleAlleles() {
  const query = $('f-search').value.trim().toLowerCase();
  const gene = $('f-gene').value;
  const kind = $('f-kind').value;
  const hap = $('f-hap').value;
  const place = $('f-place').value;
  const included = $('f-incl').value;
  return state.alleles.filter((a) => {
    if (place && a.locus_status !== place) return false;
    if (included && isIncluded(a) !== (included === 'in')) return false;
    if (state.verdict && a.verdict !== state.verdict) return false;
    if (state.doubt.size && !state.doubt.has(doubtOf(a))) return false;
    if (gene && a.gene !== gene) return false;
    if (kind === 'candidate' && !isCandidate(a)) return false;
    if (kind === 'trusted' && isCandidate(a)) return false;
    if (hap && a.hap_status !== hap) return false;
    if (query && !`${a.allele_name} ${a.gene} ${a.reason}`.toLowerCase().includes(query)) return false;
    return true;
  });
}

/** Everything that narrows the alleles on display, each with the way
 *  to take it away again. */
function activeFilters() {
  const active = [];
  const field = (id, words) => {
    const value = $(id).value.trim();
    if (value) active.push({ label: words(value), clear: () => { $(id).value = ''; } });
  };
  if (state.verdict) active.push({ label: `Verdict: ${VERDICTS[state.verdict].label.toLowerCase()}`, clear: () => { state.verdict = ''; renderTiles(); } });
  if (state.doubt.size) active.push({ label: `Unsupported differences: ${[...state.doubt].sort().map((g) => DOUBT_GROUPS[g]).join(', ')}`, clear: () => state.doubt.clear() });
  field('f-search', (value) => `Search: ${value}`);
  field('f-gene', (value) => `Gene: ${value}`);
  field('f-kind', (value) => (value === 'candidate' ? 'Candidates only' : 'Trusted alleles only'));
  field('f-hap', (value) => `Haplotype: ${HAPLOTYPES[value].label.toLowerCase()}`);
  field('f-place', (value) => `Placement: ${PLACEMENTS[value].label.toLowerCase()}`);
  field('f-incl', (value) => (value === 'in' ? 'In the final table' : 'Left out of the final table'));
  return active;
}

/** What narrows the alleles on display, said in one line above them:
 *  each filter can be taken away by itself, or all at once. */
function activeLine() {
  const active = activeFilters();
  if (!active.length) return null;
  const drop = (filters) => {
    for (const filter of filters) filter.clear();
    renderAlleles();
  };
  return el('div', { class: 'narrowed', role: 'group', 'aria-label': 'Filters in use' },
    el('span', { class: 'narrowed-count' }, 'Showing ', el('b', { text: `${shown.length} of ${state.alleles.length}` }), ' alleles:'),
    active.map((filter) => el('button', { type: 'button', class: 'narrowed-filter', title: 'Remove this filter', 'aria-label': `${filter.label}. Remove this filter.`, onclick: () => drop([filter]) },
      filter.label, el('span', { 'aria-hidden': 'true', text: ' ×' }))),
    el('button', { type: 'button', class: 'primary narrowed-all', text: `Show all ${state.alleles.length} alleles`, onclick: () => drop(active) }));
}

/** The final table above the list: how many alleles are in it, the
 *  buttons that put the alleles shown into it or take them out, and its
 *  downloads. */
function renderSelection() {
  const total = state.alleles.length;
  const included = state.alleles.filter(isIncluded).length;
  const inside = shown.filter(isIncluded).length;
  const changed = byHand().length;
  const these = shown.length === total ? `all ${total}` : `the ${shown.length} shown`;
  const files = selectionFiles();
  const file = (name, label, title) => el('button', { type: 'button', class: 'link', title, text: label, onclick: () => download(`${state.prefix}.${name}`, selectionFiles()[name]) });
  $('selection').replaceChildren(
    activeLine() || '',
    el('p', { class: 'selection-count' },
      el('b', { text: `${included} of ${total}` }), ' alleles in the final table',
      shown.length === total ? null : el('span', { class: 'muted', text: ` · ${shown.length} shown, ${inside} of them included` }),
      changed ? el('span', { class: 'muted', text: ` · ${changed} decided by hand` }) : null,
      hint('What the final table is', el('span', { class: 'help-text' },
        el('span', { text: 'The final table holds the alleles you keep. An allele is in it when it is supported or identical to the reference, and out of it otherwise, until you decide differently with the tick before its name.' }),
        el('span', { text: 'The two buttons act on the alleles listed below, so filter the list first: by a verdict above, by a bar of the chart, by gene or by search.' }),
        el('span', { text: 'What you decide by hand stays when you move the limit. The analysis is kept in this browser with it.' })))),
    el('div', { class: 'selection-actions' },
      el('button', { type: 'button', class: 'link', text: `Include ${these}`, disabled: inside === shown.length ? '' : null, onclick: () => setIncluded(shown, true) }),
      el('button', { type: 'button', class: 'link', text: `Exclude ${these}`, disabled: inside === 0 ? '' : null, onclick: () => setIncluded(shown, false) }),
      changed ? el('button', { type: 'button', class: 'link', text: 'Back to the verdicts', title: 'Forget what was decided by hand: the final table follows the verdicts again.', onclick: followVerdicts }) : null,
      el('span', { class: 'selection-files' }, el('span', { class: 'muted', text: 'Download' }),
        file('alleles.included.tsv', 'Final table', `The ${included} included alleles, one row each, with everything alleles.tsv holds.`),
        files['alleles.included.fasta'] != null ? file('alleles.included.fasta', 'FASTA', `The sequences of the ${included} included alleles.`) : null,
        file('alleles.excluded.tsv', 'Left out', `The ${total - included} alleles that are not in the final table.`))));
}

/** Show every tick as the final table stands now. */
function showChoice() {
  for (const row of $('alleles').querySelectorAll('tr.pos-row[data-allele]')) {
    const allele = byName.get(row.dataset.allele);
    const included = allele ? isIncluded(allele) : true;
    row.classList.toggle('out', !included);
    row.querySelector('.row-tick').checked = included;
  }
}

// The alleles of the list as it stands, every allele by its name, and
// the names of the alleles whose details are open.
let shown = [];
let byName = new Map();
const opened = new Set();

export function renderAlleles() {
  renderDoubt();
  const rows = visibleAlleles();
  shown = rows;
  byName = new Map(state.alleles.map((a) => [a.allele_name, a]));
  renderFolds();
  renderSelection();
  const list = $('alleles');
  list.replaceChildren();
  $('count').textContent = `Showing ${rows.length} of ${state.alleles.length} alleles.`;
  if (!rows.length) {
    list.append(el('p', { class: 'muted', text: 'No allele matches these filters.' }));
    return;
  }
  const order = $('f-order').value;
  if (order) {
    // By weakest score: one table of all genes, which share no positions;
    // alleles without a score come last.
    const key = (a) => (given(a.min_score) ? Number(a.min_score) : NaN);
    const sorted = [...rows].sort((x, y) => (Number.isNaN(key(x)) ? 1 : 0) - (Number.isNaN(key(y)) ? 1 : 0) || (order === 'low' ? key(x) - key(y) : key(y) - key(x)));
    list.append(el('section', { class: 'gene' },
      el('header', {}, el('h3', { text: order === 'low' ? 'Weakest score first' : 'Strongest score first' }),
        el('p', { class: 'muted', text: 'Order by gene to see the bases each allele is judged by.' })),
      alleleTable(null, sorted, ROW)));
    return;
  }
  list.append(gridLegend() || '');
  const genes = new Map();
  for (const allele of rows) {
    if (!genes.has(allele.gene)) genes.set(allele.gene, []);
    genes.get(allele.gene).push(allele);
  }
  for (const [gene, alleles] of genes) {
    const all = state.alleles.filter((a) => a.gene === gene && a.locus_status !== 'low_identity');
    const summary = positionsSummary(gene);
    // The alleles of a gene stand in the order of their tree: the most
    // alike together.
    const drawn = alleles.length > 2 && summary ? tree(distances(gene, alleles)) : null;
    const groups = summary ? twoGroups(distances(gene, all)) : null;
    list.append(el('section', { class: 'gene' },
      el('header', {}, el('h3', { text: gene }),
        el('p', { class: 'muted', text: `${summary || plural(all.length, 'allele')}${alleles.length < all.length ? ` · ${alleles.length} of ${all.length} shown` : ''}` }),
        unplaced(all),
        groups ? el('p', { class: 'two-groups' },
          el('b', { text: 'Two groups of alleles. ' }),
          `${groups.sizes[0]} and ${groups.sizes[1]} alleles that differ from each other at ${groups.apart} or more of these positions, far more than alleles within a group. `,
          hint('What this can mean', el('span', { class: 'help-text' },
            el('span', { text: 'Alleles of one gene usually differ from each other at one or two positions. Two groups that are several positions apart, with nothing in between, are what the alleles of two separate genes look like when both carry the same name: a duplicated gene, or a gene the reference genome has in one copy and many people in two.' }),
            el('span', { text: 'It can also be two old lineages of one gene. The population data cannot tell these apart; the tab "Genes in question" shows whether one group fits another gene of the list better.' })))) : null),
      alleleTable(gene, drawn ? drawn.order.map((k) => alleles[k]) : alleles, ROW, drawn ? { lines: drawn.lines, joins: drawn.joins.map((join) => ({ ...join, left: join.left.map((k) => alleles[k].allele_name), right: join.right.map((k) => alleles[k].allele_name) })) } : null)));
  }
}

/** What the haplotype check found, where it found something to say:
 *  the whole answer is in the opened row. */
function hapPill(allele) {
  const info = HAPLOTYPES[allele.hap_status];
  if (!info || !['found_exact', 'found_with_extra', 'not_found'].includes(allele.hap_status)) return null;
  const exact = number(allele.hap_exact);
  const text = allele.hap_status === 'found_exact' ? `on ${plural(exact, 'chromosome')}` : info.label;
  return el('span', { class: `pill h-${allele.hap_status}`, title: `${info.label}. ${info.help}`, text });
}

function routeTag(allele) {
  const route = ROUTES[allele.supported_by];
  return route && allele.verdict === 'supported' ? el('span', { class: 'route', title: route.help, text: route.label }) : null;
}

/** How an allele was placed, where not cleanly. Where the run compared
 *  it with the other gene, this leads to the comparison. */
function placementPill(allele) {
  const info = PLACEMENTS[allele.locus_status];
  const other = otherGene(allele.allele_name);
  const fits = fittingGene(allele.allele_name);
  if (fits) return el('button', { type: 'button', class: 'pill p-unclean', title: `${info.help} Its sequence fits ${fits}: select to see it there.`, text: `Fits ${fits} instead`, onclick: () => showPair(allele.allele_name) });
  if (!other) return el('span', { class: 'pill p-unclean', title: info.help, text: info.label });
  return el('button', { type: 'button', class: 'pill p-unclean', title: `${info.help} Select to compare it on ${allele.gene} and ${other}.`, text: `Fits ${other} too`, onclick: () => showPair(allele.allele_name) });
}

/** A gene on a piece of the reference genome that belongs to no
 *  chromosome: its sequence is known, so its alleles are compared with
 *  it, but the population data do not reach there. Said once, above its
 *  alleles; null for any other gene. */
function unplaced(alleles) {
  const told = alleles.map((allele) => /gene on (\S+), which is not part of a chromosome/.exec(allele.notes || '')).find(Boolean);
  if (!told) return null;
  return el('p', { class: 'two-groups' },
    el('b', { text: 'No population data for this gene. ' }),
    `The reference genome has it on ${told[1]}, a piece that is not placed on a chromosome. Its sequence there is known, so the alleles are compared with it and their differences are real differences from that sequence. But the population datasets report nothing for such pieces, so no base can be judged: every allele that differs is "not assessed".`);
}

/** Why an allele is not supported, as short as a row allows: the first
 *  reason, and how many more there are in the opened row. */
function reasons(allele) {
  const all = allele.verdict === 'supported' ? [] : chips(allele.filters);
  return all.length > 1 ? [all[0], el('span', { class: 'muted more', title: all.slice(1).map((chip) => chip.textContent).join(', '), text: `+${all.length - 1}` })] : all;
}

/** What a row of the table holds besides the name and the bases of its
 *  allele (see `alleleTable`). */
const ROW = {
  opened,
  tick(allele) {
    const included = isIncluded(allele);
    const tick = el('input', { type: 'checkbox', class: 'row-tick', checked: included ? '' : null,
      'aria-label': `${allele.allele_name}: in the final table`, title: 'Ticked: in the final table. Untick to leave this allele out.' });
    tick.addEventListener('change', () => setIncluded([allele], tick.checked));
    return tick;
  },
  out: (allele) => !isIncluded(allele),
  status: (allele) => [badge(allele.verdict), scorePill(allele)],
  // What leads somewhere comes first: where room is short, the end is cut.
  notes: (allele) => el('span', { class: 'chips' },
    allele.locus_status && allele.locus_status !== 'ok' && PLACEMENTS[allele.locus_status]
      ? placementPill(allele) : null,
    routeTag(allele),
    reasons(allele),
    hapPill(allele),
    given(allele.build) && allele.build !== state.build ? el('span', { class: 'tag', title: `This gene is not on ${state.build}: the allele was judged with the data of ${allele.build}.`, text: allele.build }) : null),
  detail: alleleDetail,
};

/** Why a sequence was not placed cleanly, with the numbers behind it. */
function placementNote(allele) {
  if (!allele.locus_status || allele.locus_status === 'ok' || !PLACEMENTS[allele.locus_status]) return null;
  const at = placementOf(allele.allele_name);
  const lines = [el('b', { text: `${PLACEMENTS[allele.locus_status].label}. ` })];
  if (allele.locus_status === 'ambiguous_locus') {
    if (at && given(at.best_other_gene)) {
      const [own, other] = [Number(at.score), Number(at.best_other_score)];
      lines.push(`Compared with every gene of the list, this sequence fits ${at.best_other_gene} ${other > own ? 'better than' : 'exactly as well as'} ${allele.gene}, the gene of its name (alignment score ${other} against ${own}; ${(100 * Number(at.identity)).toFixed(1)}% identical to ${allele.gene}). `);
    } else lines.push(`This sequence fits another gene of the list at least as well as ${allele.gene}. `);
    lines.push(`It was still compared with ${allele.gene} and judged, but read the verdict with care: the two genes are near-identical copies, so a difference seen here may be the normal sequence of the other gene, and the short reads of the population data are often assigned to the wrong copy as well.`);
    const there = otherWords(allele.allele_name);
    if (there) lines.push(' ', there, ' ', el('button', { type: 'button', class: 'link', text: 'Compare it on both genes', onclick: () => showPair(allele.allele_name) }));
    else lines.push(' If the sequence belongs to the other gene, give it that gene\'s name and run again.');
  } else if (allele.locus_status === 'low_identity') {
    lines.push(`The sequence is ${at && given(at.identity) ? `only ${(100 * Number(at.identity)).toFixed(1)}% identical` : 'too different'} to ${allele.gene}, so no differences were called. Check that the name is right, or that the sequence is complete and in one piece.`);
  } else lines.push(PLACEMENTS[allele.locus_status].help);
  // Without a place, but with a gene the sequence fits.
  const fits = fittingGene(allele.allele_name);
  if (fits) lines.push(` Its sequence fits ${fits}. `, otherWords(allele.allele_name), ' ', el('button', { type: 'button', class: 'link', text: `See it on ${fits}`, onclick: () => showPair(allele.allele_name) }));
  return el('p', { class: 'placement-note' }, lines);
}

/** Why the allele has this verdict and not the next one: the rule, with
 *  the numbers of its weakest difference. */
function verdictRule(allele, variants) {
  if (!['inconclusive', 'needs_confirmation'].includes(allele.verdict) || allele.filters === 'sequence_not_in_panel') return null;
  const open = [...variants, ...(state.reference.get(allele.allele_name) || [])].filter((v) => v.verdict === allele.verdict);
  if (!open.length) return null;
  const weakest = open.reduce((low, v) => (given(v.score) && (!given(low.score) || Number(v.score) < Number(low.score)) ? v : low), open[0]);
  const what = weakest.carries === 'reference' ? `reference base ${weakest.reference_bases}` : changeWords(weakest);
  const name = given(weakest.rsid) ? `${weakest.rsid}${weakest.carries === 'reference' ? ' (where the allele has the reference base)' : ''}` : `the ${what} at position ${weakest.aln_pos}`;
  const scored = given(weakest.score) ? `${name} scores ${scoreText(Number(weakest.score))}` : `${name} has no score and ${weakest.class === 'absent' ? 'was never seen' : 'was seen too rarely to tell'}`;
  const rule = allele.verdict === 'needs_confirmation'
    ? `A score of ${CONFIRM} or less means the frequency is what an arbitrary base change looks like, so the allele needs confirmation.`
    : `A score between ${CONFIRM} and ${state.limit} means the frequency cannot tell either way, so the allele is inconclusive.`;
  return el('p', { class: 'muted', text: `An allele is only as well supported as its weakest base: ${scored}. ${given(weakest.score) ? rule : ''} The limits are ${CONFIRM} for "needs confirmation" and ${state.limit} for "supported"; the haplotype check can still support an allele whose single bases fall short.` });
}

function alleleDetail(allele) {
  const placement = placementNote(allele);
  const variants = state.variants.get(allele.allele_name) || [];
  // Genome position of each difference -> opens its evidence in the table.
  const opened = new Map();
  const parts = [detailSection('Verdict', null,
    el('p', { class: 'reason' }, badge(allele.verdict), ' ', idWords(allele.reason).replace(/variant\(s\)/g, variants.length === 1 ? 'difference' : 'differences').replace(/\bvariants\b/g, 'differences')),
    verdictRule(allele, variants),
    placement,
    referenceWords(allele) ? el('p', { text: referenceWords(allele) }) : null,
    given(allele.notes) ? el('p', { class: 'muted', text: `Keep in mind: ${allele.notes.replace(/(\d+) difference\(s\)/g, (_, n) => plural(Number(n), 'difference')).replace(' (column site_quality says why)', '')}.` }) : null)];
  if (variants.length) parts.push(detailSection('Differences from the reference genome', 'Is each difference, taken by itself, carried by people?', variantTable(variants, opened)));
  const hap = haplotypePanel(allele);
  if (hap) parts.push(hap);
  const block = state.alignments.get(allele.gene);
  if (block) parts.push(detailSection('Alignment', 'Where do the differences lie in the sequence, and what do the other alleles of the gene have there?', alignmentPanel(block, allele.allele_name, opened)));
  return parts;
}

/** The list and the filters of the results page answer to typing. */
export function wireResults() {
  for (const id of ['f-search', 'f-gene', 'f-kind', 'f-hap', 'f-place', 'f-incl', 'f-order']) $(id).addEventListener('input', renderAlleles);
}

/** Show one allele among the alleles of its gene, opened: from a name
 *  anywhere on the page. */
function showAllele(name) {
  const allele = state.alleles.find((a) => a.allele_name === name);
  if (!allele) return;
  state.verdict = '';
  state.doubt.clear();
  renderTiles();
  for (const id of ['f-search', 'f-kind', 'f-hap', 'f-place', 'f-incl', 'f-order']) $(id).value = '';
  $('f-gene').value = allele.gene;
  opened.add(name);
  selectTab('tab-alleles');
  renderAlleles();
  const row = [...$('alleles').querySelectorAll('tr.pos-row[data-allele]')].find((r) => r.dataset.allele === name);
  if (row) row.scrollIntoView({ block: 'start', behavior: 'smooth' });
}

/** Show the alleles of one verdict, of the candidates or the trusted
 *  alleles or both, in the list. */
function showVerdict(verdict, kind = '') {
  state.verdict = verdict;
  state.doubt.clear();
  renderTiles();
  for (const id of ['f-search', 'f-gene', 'f-hap', 'f-place', 'f-incl']) $(id).value = '';
  $('f-kind').value = kind;
  $('fold-filters').open = Boolean(kind);
  selectTab('tab-alleles');
  renderAlleles();
  $('tiles').scrollIntoView({ block: 'start', behavior: 'smooth' });
}

// Other parts of the page lead to the list by saying what to show.
on('show-allele', showAllele);
on('show-verdict', showVerdict);
on('show-placement', showPlacement);

// Another limit gives other verdicts: everything that shows them follows.
on('verdicts', () => {
  renderTiles();
  renderAlleles();
  renderMethod();
  renderReport();
  renderFiles();
});

// The final table changed: the ticks, its count and its files follow.
on('choice', () => {
  if ($('f-incl').value) renderAlleles();
  else {
    showChoice();
    renderSelection();
  }
  renderFiles();
});
