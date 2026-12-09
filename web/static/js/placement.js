// Genes that the alleles cannot tell apart. Where an allele fits another
// gene at least as well as the one it is placed on, the run places every
// allele of the two genes on the other gene as well (other_genes.tsv)
// and lays it under both references (other_genes.txt). This page shows
// the two genes side by side: which gene each allele looks like at the
// positions where the genes differ, and what would change if it were
// placed on the other one. Alleles can be marked to be placed elsewhere,
// and the analysis run again with them there.

import { $, el, hint, keepWidth, plural, selectTab } from './dom.js?v=BUILD';
import { aliasText } from './names.js?v=BUILD';
import { canRunAgain, runAgain } from './rerun.js?v=BUILD';
import { emit, state } from './state.js?v=BUILD';
import { given, parseTSV } from './tsv.js?v=BUILD';
import { VERDICTS, scoreText, sortGenes } from './words.js?v=BUILD';

// The alleles of the comparison by name, and the alleles marked to be
// placed on another gene: name -> gene.
let others = new Map();
// The references of two genes under each other, by `first|second`.
let references = new Map();
const moves = new Map();
// The alleles whose three rows are on display.
const unfolded = new Set();

/** Read the comparison of a run; without one the tab is not offered. */
export function loadPlacement(files) {
  others = new Map();
  moves.clear();
  unfolded.clear();
  for (const row of files['other_genes.tsv'] ? parseTSV(files['other_genes.tsv']) : []) others.set(row.allele_name, row);
  references = new Map();
  const lines = (files['other_genes.txt'] || '').split('\n');
  lines.forEach((line, at) => {
    if (line.startsWith('=')) {
      const [first, second, before = '0'] = line.slice(1).split('\t');
      references.set(`${first}|${second}`, { first, second, rows: [lines[at + 1] || '', lines[at + 2] || ''], before: Number(before) });
    }
    if (!line.startsWith('>')) return;
    const [name, , , first = '0', second = '0'] = line.slice(1).split('\t');
    const row = others.get(name);
    if (row) row.linked = { own: lines[at + 1] || '', allele: lines[at + 2] || '', other: lines[at + 3] || '', offsets: [Number(first), Number(second)] };
  });
  // Alleles that fit another gene, and no comparison: the results are
  // those of an earlier version, which made none.
  const earlier = !others.size && state.alleles.some((allele) => allele.locus_status === 'ambiguous_locus');
  $('tab-placement').hidden = !others.size && !earlier;
  if (others.size) renderPlacement();
  else if (earlier) {
    const fits = state.alleles.filter((allele) => allele.locus_status === 'ambiguous_locus').length;
    $('view-placement').replaceChildren(el('div', { class: 'panel earlier' },
      el('p', {}, el('b', { text: `${plural(fits, 'allele')} fit${fits === 1 ? 's' : ''} another gene at least as well as ${fits === 1 ? 'its' : 'their'} own. ` }),
        'These results were made by an earlier version of igpop, which did not yet compare such alleles on both genes.'),
      canRunAgain()
        ? el('p', {}, 'Run the analysis again to see the two genes side by side and to place alleles on the other gene. The population data are kept in this browser, so it takes far less time than the first run. ',
          el('button', { type: 'button', class: 'primary', id: 'earlier-run', text: 'Run again', onclick: () => runAgain() }))
        : el('p', { class: 'muted', text: 'They were opened from files, so the page cannot run them again: analyse the FASTA file again, here or on the command line.' })));
  } else $('view-placement').replaceChildren();
}

/** Is the gene of this allele in question, and with which gene? */
export const otherGene = (name) => {
  const row = others.get(name);
  return row && row.fits !== 'own_gene_better' ? row.other_gene : null;
};

const inQuestion = (row) => row.fits !== 'own_gene_better';

/** What would come out for an allele on the other gene, in a sentence;
 *  null if its gene is not in question. */
export function otherWords(name) {
  const row = others.get(name);
  if (!row || !inQuestion(row)) return null;
  const differences = Number(row.other_n_variants);
  const verdict = (VERDICTS[row.other_verdict] || { label: row.other_verdict }).label.toLowerCase();
  const found = given(row.other_hap_exact) && Number(row.other_hap_exact) > 0 ? `, and its whole sequence is on ${plural(Number(row.other_hap_exact), 'phased chromosome')} there` : '';
  return differences
    ? `Placed on ${row.other_gene} it has ${plural(differences, 'difference')} (here ${row.n_variants}), ${row.other_unsupported} of them not supported${found}: judged by these it would be ${verdict}.`
    : `Placed on ${row.other_gene} it is identical to the reference${found}.`;
}

/** The pairs of genes, each with its alleles: those of the first gene,
 *  then those of the second; within a gene the alleles in question first. */
function pairs() {
  const found = new Map();
  for (const row of others.values()) {
    // In the order the run laid the two references under each other.
    const [first, second] = references.has(`${row.other_gene}|${row.gene}`) ? [row.other_gene, row.gene] : references.has(`${row.gene}|${row.other_gene}`) ? [row.gene, row.other_gene] : [row.gene, row.other_gene].sort(sortGenes);
    const key = `${first}|${second}`;
    if (!found.has(key)) found.set(key, { first, second, rows: [] });
    found.get(key).rows.push(row);
  }
  const rank = { other_gene_better: 0, equally: 1, own_gene_better: 2 };
  for (const pair of found.values()) {
    pair.rows.sort((x, y) => (x.gene === pair.first ? 0 : 1) - (y.gene === pair.first ? 0 : 1) || rank[x.fits] - rank[y.fits] || sortGenes(x.allele_name, y.allele_name));
    pair.columns = differing(pair);
  }
  return [...found.values()].sort((x, y) => y.rows.filter(inQuestion).length - x.rows.filter(inQuestion).length || sortGenes(x.first, y.first));
}

/** What an allele has at every position of the gene it is placed on:
 *  position -> base (`-` where it lacks the base), and the bases it has
 *  after a position that the gene lacks. Positions count from 1 at the
 *  first base of the gene. */
function onItsGene(row) {
  const bases = new Map();
  const extra = new Map();
  let position = row.linked.offsets[0];
  const { own, allele } = row.linked;
  for (let c = 0; c < own.length; c += 1) {
    if (own[c] !== '-') {
      position += 1;
      bases.set(position, allele[c]);
    } else if (allele[c] !== '-') extra.set(position, (extra.get(position) || '') + allele[c]);
  }
  return { bases, extra };
}

/** The positions at which the two genes of a pair differ, and what every
 *  allele has there. The two references are laid under each other once,
 *  by the run, and every allele is read on the gene it is placed on, so
 *  that all alleles stand in the same columns. A position is counted
 *  along the first gene; bases only the second gene has come after the
 *  position before them. Returns the positions in order, each
 *  { label, first, second, of: name -> base }. */
function differing(pair) {
  const reference = references.get(`${pair.first}|${pair.second}`);
  if (!reference) return [];
  const [a, b] = reference.rows;
  const columns = [];
  // Where the walk stands in each gene, and how many bases of the other
  // gene have gone by since without a base of this one.
  const at = { first: 0, second: reference.before, firstGap: 0, secondGap: 0 };
  for (let c = 0; c < a.length; c += 1) {
    if (a[c] !== '-') { at.first += 1; at.firstGap = 0; } else at.firstGap += 1;
    if (b[c] !== '-') { at.second += 1; at.secondGap = 0; } else at.secondGap += 1;
    if (a[c] === b[c]) continue;
    columns.push({
      label: at.firstGap ? (at.firstGap === 1 ? `${at.first}+` : '+') : String(at.first),
      first: a[c],
      second: b[c],
      where: { first: [at.first, at.firstGap], second: [at.second, at.secondGap] },
      of: new Map(),
    });
  }
  for (const row of pair.rows) {
    if (!row.linked) continue;
    const { bases, extra } = onItsGene(row);
    const mine = row.gene === pair.first ? 'first' : 'second';
    const covered = [...bases.keys()];
    const [from, to] = [Math.min(...covered), Math.max(...covered)];
    for (const column of columns) {
      const [position, gap] = column.where[mine];
      if (position < from || position > to) continue;
      // A base of its gene, or the place after it where only the other
      // gene has bases: the allele has one there only if it has more
      // than its gene.
      column.of.set(row.allele_name, gap ? (extra.get(position) || '')[gap - 1] || '-' : bases.get(position));
    }
  }
  return columns;
}

const likeness = (base, column) => (base === column.first ? 'first' : base === column.second ? 'second' : 'neither');

/** One number on both genes: on the gene of the run, then on the other. */
function both(here, there, same = '') {
  return el('span', { class: `two${here === there ? ' same' : ''}`, title: same }, el('span', { text: here }), el('i', { 'aria-hidden': 'true', text: '→' }), el('span', { class: 'sr', text: ' on the other gene: ' }), el('span', { text: there }));
}

const scoreOf = (cell) => (given(cell) ? scoreText(Number(cell)) : '–');

function verdictMark(verdict) {
  const v = VERDICTS[verdict] || { label: verdict, icon: '' };
  return el('span', { class: `mark v-${verdict}`, title: v.label }, el('i', { 'aria-hidden': 'true', text: v.icon }), el('span', { class: 'sr', text: v.label }));
}

/** The three rows of an allele: the references of both genes with the
 *  allele between them, base under base. A base of a reference that the
 *  allele does not have is marked. */
function linkedRows(row) {
  const { own, allele, other } = row.linked;
  const marked = (reference, cls) => {
    const parts = [];
    let run = '';
    let differs = false;
    const flush = () => {
      if (run) parts.push(differs ? el('b', { class: cls, text: run }) : run);
      run = '';
    };
    for (let c = 0; c < reference.length; c += 1) {
      const now = reference[c] !== allele[c];
      if (now !== differs) { flush(); differs = now; }
      run += reference[c];
    }
    flush();
    return parts;
  };
  // A number above every tenth base of the allele.
  let ruler = '';
  let base = 0;
  for (let c = 0; c < allele.length; c += 1) {
    if (allele[c] !== '-') base += 1;
    if (allele[c] !== '-' && base % 10 === 0) ruler = ruler.slice(0, Math.max(0, c + 1 - String(base).length)).padEnd(c + 1 - String(base).length, ' ') + String(base);
  }
  const count = (reference) => [...reference].filter((ch, c) => ch !== allele[c]).length;
  const line = (label, content, cls = '') => el('div', { class: `under-line ${cls}` }, el('span', { class: 'under-name', text: label }), el('span', { class: 'under-seq' }, content));
  return el('div', { class: 'under' },
    el('p', { class: 'muted' }, `${row.allele_name} between the references of the two genes, base under base. It differs from ${row.gene} at ${plural(count(own), 'place')} and from ${row.other_gene} at ${plural(count(other), 'place')}; these are marked. `,
      el('button', { type: 'button', class: 'link', text: `Show it among the alleles of ${row.gene}`, onclick: () => emit('show-allele', row.allele_name) })),
    el('div', { class: 'under-rows', tabindex: '0', role: 'group', 'aria-label': `${row.allele_name} under the references of ${row.gene} and ${row.other_gene}` },
      line('base of the allele', ruler.padEnd(allele.length, ' '), 'under-ruler'),
      line(row.gene, marked(own, row.gene === row.pairFirst ? 'like-first' : 'like-second')),
      line(row.allele_name, allele, 'under-allele'),
      line(row.other_gene, marked(other, row.other_gene === row.pairFirst ? 'like-first' : 'like-second'))));
}

function fitWords(row) {
  const [own, other] = [row.alignment_score, row.other_alignment_score];
  if (row.fits === 'other_gene_better') return el('span', { class: 'fit fit-other', title: `Alignment score ${other} on ${row.other_gene} against ${own} on ${row.gene}` }, `${row.other_gene} better`);
  if (row.fits === 'equally') return el('span', { class: 'fit fit-equal', title: `Alignment score ${own} on both genes` }, 'both equally');
  return el('span', { class: 'fit muted', title: `Alignment score ${own} on ${row.gene} against ${other} on ${row.other_gene}` }, 'its gene');
}

function pairSection(pair) {
  const open = pair.rows.filter(inQuestion);
  const key = (cls, text) => el('span', { class: 'key' }, el('b', { class: `like ${cls}`, text: 'A' }), ` ${text}`);
  const head = el('thead', {},
    el('tr', {},
      el('th', { scope: 'col', text: 'Allele' }),
      el('th', { scope: 'col', text: 'Placed on' }),
      el('th', { scope: 'col', text: 'Place on' }),
      el('th', { scope: 'col', text: 'Fits' }),
      el('th', { scope: 'col', colspan: Math.max(1, pair.columns.length), class: 'like-head', text: 'Genes differ at' }),
      el('th', { scope: 'col' }, 'Differences', hint('What the arrows mean', el('span', { class: 'help-text' },
        el('span', { text: 'Each of these columns gives two values: for the gene the allele is placed on, and, after the arrow, for the other gene of the pair.' }),
        el('span', { text: 'On the other gene the allele is judged by its own differences and by its whole sequence on phased chromosomes. The run that places it there also judges it by the reference bases at the variable positions of that gene, and fits the score again, so a verdict can still come out differently.' }),
        el('span', { text: 'For an allele that fits its own gene, the values after the arrow show how much worse it would do on the other gene: its companions are listed for the pattern in the columns before, not because they should move.' })))),
      el('th', { scope: 'col', text: 'Weakest score' }),
      el('th', { scope: 'col', text: 'Verdict' }),
      el('th', { scope: 'col', title: 'Phased chromosomes that carry exactly this sequence', text: 'On chromosomes' })),
    pair.columns.length ? el('tr', { class: 'like-positions' }, el('th', { scope: 'row', colspan: 4, text: `position in ${pair.first}` }),
      pair.columns.map((column) => el('td', { title: `${pair.first} has ${column.first === '-' ? 'no base' : column.first}, ${pair.second} has ${column.second === '-' ? 'no base' : column.second}`, text: column.label })),
      el('td', { colspan: 4 })) : null,
    pair.columns.length ? [[pair.first, 'first'], [pair.second, 'second']].map(([gene, which]) => el('tr', { class: 'like-reference' },
      el('th', { scope: 'row', colspan: 4, text: `${gene}, reference` }),
      pair.columns.map((column) => el('td', {}, el('b', { class: `like like-${which}`, text: column[which] }))),
      el('td', { colspan: 4 }))) : null);

  const body = el('tbody', {});
  for (const row of pair.rows) {
    row.pairFirst = pair.first;
    const target = moves.get(row.allele_name);
    const name = el('button', { type: 'button', class: 'pair-name', 'aria-expanded': String(unfolded.has(row.allele_name)), title: 'Show the allele under the references of both genes', text: row.allele_name });
    const move = el('button', { type: 'button', class: `ghost move${target ? ' chosen' : ''}`, 'aria-pressed': String(Boolean(target)), disabled: canRunAgain() ? null : '',
      title: canRunAgain() ? '' : 'These results cannot be run again here: the page does not have their sequences.', text: target ? `${row.other_gene} ✓` : row.other_gene });
    move.addEventListener('click', () => {
      if (moves.has(row.allele_name)) moves.delete(row.allele_name); else moves.set(row.allele_name, row.other_gene);
      renderPlacement();
    });
    const line = el('tr', { class: `pair-row${inQuestion(row) ? ' open-question' : ''}${target ? ' moving' : ''}`, 'data-allele': row.allele_name },
      el('th', { scope: 'row' }, name),
      el('td', {}, el('b', { class: `like like-${row.gene === pair.first ? 'first' : 'second'} gene-chip`, text: row.gene })),
      el('td', {}, move),
      el('td', {}, fitWords(row)),
      pair.columns.length ? pair.columns.map((column) => {
        const base = column.of.get(row.allele_name);
        if (base == null) return el('td', { class: 'like-cell', 'aria-label': 'not covered' });
        const which = likeness(base, column);
        return el('td', { class: 'like-cell' }, el('b', { class: `like like-${which}`, title: which === 'neither' ? `${base === '-' ? 'no base' : base}: neither gene has this` : `${base === '-' ? 'no base' : base}, as ${which === 'first' ? pair.first : pair.second}`, text: base }));
      }) : el('td', { class: 'muted', text: 'the references are identical where the alleles reach' }),
      el('td', {}, both(row.n_variants, row.other_n_variants, `${row.unsupported} not supported on ${row.gene}, ${row.other_unsupported} on ${row.other_gene}`)),
      el('td', {}, both(scoreOf(row.min_score), scoreOf(row.other_min_score))),
      el('td', { class: row.verdict !== row.other_verdict && inQuestion(row) ? 'changes' : '' }, verdictMark(row.verdict), el('i', { 'aria-hidden': 'true', text: ' → ' }), verdictMark(row.other_verdict)),
      el('td', {}, both(given(row.hap_exact) ? Number(row.hap_exact).toLocaleString('en') : '–', given(row.other_hap_exact) ? Number(row.other_hap_exact).toLocaleString('en') : '–')));
    const detail = el('tr', { class: 'pair-detail', hidden: !unfolded.has(row.allele_name) }, el('td', { colspan: 8 + Math.max(1, pair.columns.length) }, unfolded.has(row.allele_name) && row.linked ? linkedRows(row) : null));
    name.addEventListener('click', () => {
      if (unfolded.has(row.allele_name)) unfolded.delete(row.allele_name); else unfolded.add(row.allele_name);
      const shown = unfolded.has(row.allele_name);
      name.setAttribute('aria-expanded', String(shown));
      detail.hidden = !shown;
      if (shown && !detail.firstChild.childElementCount && row.linked) detail.firstChild.append(linkedRows(row));
    });
    body.append(line, detail);
  }
  const better = open.filter((row) => row.fits === 'other_gene_better');
  const said = [
    better.length ? `${plural(better.length, 'allele')} fit${better.length === 1 ? 's' : ''} the other gene better` : null,
    open.length - better.length ? `${plural(open.length - better.length, 'allele')} fit${open.length - better.length === 1 ? 's' : ''} both equally` : null,
  ].filter(Boolean).join(', ');
  // Without an allele in question the pair is here because alleles named
  // after one of the genes were placed on the other.
  const away = pair.rows.filter((row) => row.allele_name.split('*')[0] !== row.gene).length;
  const why = said || (away ? `${plural(away, 'allele')} named after one of these genes ${away === 1 ? 'is' : 'are'} placed on the other, where ${away === 1 ? 'it fits' : 'they fit'} better` : 'no allele in question');
  return el('section', { class: 'gene pair', 'data-pair': `${pair.first}|${pair.second}` },
    el('header', {}, el('h3', { text: `${pair.first} and ${pair.second}` }),
      el('p', { class: 'muted', text: `${why} · the references differ at ${plural(pair.columns.length, 'position')} · ${plural(pair.rows.length, 'allele')} on the two genes` })),
    el('p', { class: 'legend' }, key('like-first', `as ${pair.first}`), key('like-second', `as ${pair.second}`), key('like-neither', 'as neither')),
    keepWidth(el('div', { class: 'scroll' }, el('table', { class: 'pair-table' }, head, body))));
}

/** The alias lines that place the marked alleles on their other gene. */
const aliasLines = () => [...moves].map(([name, gene]) => `${name}\t${gene}`).join('\n');

export function renderPlacement() {
  const all = pairs();
  const open = [...others.values()].filter(inQuestion);
  const better = open.filter((row) => row.fits === 'other_gene_better');
  const can = canRunAgain();
  const bar = el('div', { class: 'selection place-bar' },
    el('p', { class: 'selection-count' },
      el('b', { text: plural(moves.size, 'allele') }), ' marked to be placed on another gene',
      hint('How this works', el('span', { class: 'help-text' },
        el('span', { text: 'An allele is placed on the gene of its name. Where two genes are near-identical copies, the name can be wrong: the sequence then fits the other gene better, and its differences are judged against the wrong reference.' }),
        el('span', { text: 'Mark alleles with the button in its row, or all that fit another gene better at once, and run again. The alleles of both genes are then judged together as they are newly placed, which can change the verdicts of their companions too.' }),
        el('span', { text: 'The new run is kept as an analysis of its own, so the two can be compared. On the command line, --remap places every allele on the gene it fits better.' })))),
    el('div', { class: 'selection-actions' },
      el('button', { type: 'button', class: 'link', disabled: can && better.some((row) => !moves.has(row.allele_name)) ? null : '', text: `Mark the ${better.length} that fit another gene better`,
        onclick: () => { for (const row of better) moves.set(row.allele_name, row.other_gene); renderPlacement(); } }),
      el('button', { type: 'button', class: 'link', disabled: moves.size ? null : '', text: 'Unmark all', onclick: () => { moves.clear(); renderPlacement(); } }),
      el('button', { type: 'button', class: 'primary', id: 'place-run', disabled: can && moves.size ? null : '', text: moves.size ? `Run again with ${plural(moves.size, 'allele')} placed there` : 'Run again',
        onclick: () => runAgain({ aliases: [state.job ? state.job.aliases || '' : aliasText(), aliasLines()].join('\n') }) })),
    can ? null : el('p', { class: 'muted', text: 'These results were opened from files, so the page cannot run them again. On the command line, --remap places every allele on the gene it fits better.' }));
  $('view-placement').replaceChildren(
    el('p', { class: 'lead', text: `${plural(open.length, 'allele')} fit${open.length === 1 ? 's' : ''} another gene at least as well as the gene ${open.length === 1 ? 'it is' : 'they are'} placed on${better.length ? `, ${better.length} of them better` : ''}. Each table sets two such genes side by side, with every allele of both: which gene an allele looks like where the two differ, and what would change on the other gene.` }),
    bar,
    ...all.map(pairSection));
}

/** Show the pair of an allele, with the allele in view. */
export function showPair(name) {
  if (!others.has(name)) return;
  unfolded.add(name);
  renderPlacement();
  selectTab('tab-placement');
  const row = [...$('view-placement').querySelectorAll('tr.pair-row')].find((r) => r.dataset.allele === name);
  if (row) row.scrollIntoView({ block: 'center', behavior: 'smooth' });
}
