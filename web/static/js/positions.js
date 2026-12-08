// The variable positions of a gene: every allele of the gene at every
// position where one of them differs from the reference genome by one
// base. An allele is judged at each of them: by its own base where it
// differs, by the reference base where it does not. Everything here
// comes from positions.tsv, one row per judged base.

import { el, hint, plural } from './dom.js?v=BUILD';
import { state } from './state.js?v=BUILD';
import { given, parseBlock, parseTSV } from './tsv.js?v=BUILD';
import { populations } from './populations.js?v=BUILD';
import { barWidth } from './variants.js?v=BUILD';
import { VERDICTS, badge, chips, percent, scoreText } from './words.js?v=BUILD';

const COMPLEMENT = { A: 'T', C: 'G', G: 'C', T: 'A' };

/** A base as the gene reads it: the tables write the forward strand of
 *  the genome, and a gene on the reverse strand reads the other one. */
const inGene = (base, strand) => (strand === '-' ? COMPLEMENT[base] || base : base);

/** Read positions.tsv into `state`: per gene its variable positions and
 *  the judged base of each allele at each of them, and per allele the
 *  reference bases it is judged by. A difference is the row of
 *  variants.tsv itself, so that the two always show the same verdict. */
export function loadPositions(files) {
  state.genes = new Map();
  state.reference = new Map();
  const key = (row) => [row.allele_name, row.genome_pos, row.reference_bases, row.query_variant].join('|');
  const differences = new Map();
  for (const rows of state.variants.values()) for (const v of rows) differences.set(key(v), v);
  for (const row of files['positions.tsv'] ? parseTSV(files['positions.tsv']) : []) {
    row.query_variant = row.allele_bases;
    const reference = row.carries === 'reference';
    if (!reference && row.type !== 'SNV') continue;
    const cell = reference ? row : differences.get(key(row)) || row;
    if (reference) {
      if (!state.reference.has(row.allele_name)) state.reference.set(row.allele_name, []);
      state.reference.get(row.allele_name).push(row);
    }
    if (!state.genes.has(row.gene)) state.genes.set(row.gene, { strand: row.strand, sites: new Map(), cells: new Map() });
    const gene = state.genes.get(row.gene);
    const pos = Number(row.genome_pos);
    if (!gene.sites.has(pos)) gene.sites.set(pos, { pos, rsid: '.', reference: row.reference_bases, at: new Map(), differ: [] });
    const site = gene.sites.get(pos);
    if (given(row.rsid) && (reference || !given(site.rsid))) site.rsid = row.rsid;
    site.at.set(row.aln_pos, (site.at.get(row.aln_pos) || 0) + 1);
    if (!reference) site.differ.push(row.allele_name);
    if (!gene.cells.has(row.allele_name)) gene.cells.set(row.allele_name, new Map());
    gene.cells.get(row.allele_name).set(pos, cell);
  }
  for (const gene of state.genes.values()) {
    // In the direction of the gene, like the alignment.
    gene.order = [...gene.sites.values()].sort((a, b) => (gene.strand === '-' ? b.pos - a.pos : a.pos - b.pos));
    // Alleles of one gene can begin at different bases: a position takes
    // the number most of them give it.
    for (const site of gene.order) site.number = [...site.at].sort((a, b) => b[1] - a[1])[0][0];
  }
}

const isReference = (cell) => cell.carries === 'reference';

/** Who carries a judged base, one line per dataset: the chromosomes with
 *  it among those examined. A study relayed by dbSNP has no total of its
 *  own, so the study with the highest frequency stands for it. */
function carriers(cell) {
  const lines = [];
  const without = [];
  for (const from of populations(cell)) {
    const best = from.rows.reduce((top, row) => (row.an && row.ac / row.an > top.ac / top.an ? row : top), { ac: 0, an: 1 });
    const [name, ac, an] = from.total ? [from.source, from.total.ac, from.total.an] : [`${from.source}: ${best.name}`, best.ac, best.an];
    if (!(ac > 0)) { without.push(from.source); continue; }
    lines.push(
      el('span', { class: 'tip-name', text: name }),
      el('span', { class: 'tip-track' }, el('i', { style: `width:${barWidth(ac / an)}` })),
      el('span', { class: 'tip-count', text: `${from.total ? '' : '~'}${ac.toLocaleString('en')} of ${an.toLocaleString('en')}` }),
      el('span', { class: 'tip-share', text: percent(ac / an) }));
  }
  const support = Number(cell.support);
  return el('span', { class: 'people-tip' },
    lines.length ? el('span', { class: 'tip-rows' }, lines) : el('span', { text: cell.verdict === 'not_assessed' ? 'No population data could be read for this position.' : 'No dataset has seen this base at this position.' }),
    without.length && lines.length ? el('span', { class: 'tip-none', text: `Not seen in: ${without.join('; ')}.` }) : null,
    lines.length ? el('span', { class: 'tip-none', text: 'Chromosomes that carry this base, of those examined. Bars run from 0.0001% to 100% in steps of ten; the line marks 1%.' }) : null,
    support > 0 || given(cell.score) ? el('span', { class: 'tip-foot' },
      support > 0 ? el('span', {}, 'Lowest plausible frequency ', el('b', { text: percent(support) })) : el('span', { text: 'Never seen' }),
      given(cell.score) ? el('span', {}, 'Score ', el('b', { text: scoreText(Number(cell.score)) })) : null) : null);
}

/** How the judged bases of some alleles came out, as counts by verdict. */
function tally(cells) {
  const counts = {};
  for (const cell of cells) counts[cell.verdict] = (counts[cell.verdict] || 0) + 1;
  return Object.keys(VERDICTS).filter((verdict) => counts[verdict]).map((verdict) => `${counts[verdict]} ${VERDICTS[verdict].label.toLowerCase()}`).join(', ');
}

/** The variable positions of a gene in one sentence, or null if no
 *  allele of the gene differs from the reference by a single base. */
export function positionsSummary(geneName) {
  const gene = state.genes.get(geneName);
  if (!gene || !gene.order.length) return null;
  const judged = [...gene.cells.values()].flatMap((cells) => [...cells.values()]);
  return `${plural(gene.cells.size, 'allele')} judged at ${plural(gene.order.length, 'variable position')}: ${judged.length} bases, ${tally(judged)}`;
}

/** What an allele has at the positions where only other alleles of its
 *  gene differ, in words, or null if there is no such position. */
export function referenceWords(allele) {
  const rows = state.reference.get(allele.allele_name) || [];
  if (!rows.length) return null;
  const weak = rows.filter((row) => ['inconclusive', 'needs_confirmation'].includes(row.verdict));
  const unknown = rows.filter((row) => row.verdict === 'not_assessed');
  const scores = rows.filter((row) => given(row.score)).map((row) => Number(row.score));
  const where = `At ${plural(rows.length, 'position')} this allele has the base of the reference genome while another allele of ${allele.gene} differs. `;
  const name = (row) => (given(row.rsid) ? row.rsid : `position ${row.aln_pos}`);
  if (weak.length) return `${where}The reference base lacks population support at ${weak.length} of them (${weak.map(name).join(', ')}), and that counts against the allele like an unsupported difference.`;
  const supported = rows.length - unknown.length;
  const carried = supported === rows.length
    ? (rows.length === 1 ? 'That reference base is carried by people' : `All ${rows.length} reference bases are carried by people`)
    : `${supported} of the reference bases are carried by people`;
  return `${where}${carried}${scores.length ? ` (lowest score ${Math.min(...scores) >= 10 ? Math.min(...scores).toFixed(0) : Math.min(...scores).toPrecision(2)})` : ''}${unknown.length ? `; ${unknown.length} could not be looked up for lack of population data, which is not held against the allele` : ''}.`;
}

/** The grid of a gene: its alleles down, its variable positions across,
 *  one judged base in every cell. `current` is the allele to mark. */
export function positionsGrid(geneName, current = '') {
  const gene = state.genes.get(geneName);
  if (!gene || !gene.order.length) return null;
  const sites = gene.order;
  // Alleles too different from the gene have no bases called and no row.
  const all = state.alleles.filter((a) => a.gene === geneName && a.locus_status !== 'low_identity');
  // The marked allele comes first, as in the alignment.
  const alleles = [...all.filter((a) => a.allele_name === current), ...all.filter((a) => a.allele_name !== current)];
  // The alignment says what an allele has where it has no judged base:
  // nothing (not covered) or a missing base (inside a deletion).
  const block = state.alignments.get(geneName);
  const aln = block ? parseBlock(block) : null;
  const column = new Map(aln ? sites.map((site) => [site.pos, aln.positions.indexOf(site.pos)]) : []);
  const unjudged = (name, site) => {
    const c = column.get(site.pos);
    const piece = aln && c >= 0 ? (aln.rows.get(name) || '')[c] || ' ' : ' ';
    return piece === '-' ? 'deleted' : piece === ' ' ? 'uncovered' : 'other';
  };

  const tip = el('div', { class: 'aln-tip pos-tip', role: 'status', hidden: true });
  const describe = (allele, site) => {
    const cell = gene.cells.get(allele.allele_name)?.get(site.pos);
    const where = el('span', { class: 'muted', text: `${given(site.rsid) ? `${site.rsid}, ` : ''}${cell ? `base ${cell.aln_pos} of the allele, ` : ''}${allele.build || state.build} ${cell ? cell.contig : ''}:${site.pos.toLocaleString('en')}` });
    if (!cell) {
      const kind = unjudged(allele.allele_name, site);
      return [el('b', { text: allele.allele_name }), where,
        el('span', { text: kind === 'deleted' ? 'This base is missing from the allele. The deletion is judged as a whole, in the table of the allele.'
          : kind === 'uncovered' ? 'The allele does not reach this position, so it is not judged here.'
            : 'The allele is changed here by an insertion or deletion, which is judged in the table of the allele.' })];
    }
    const [from, to] = [inGene(site.reference, gene.strand), inGene(cell.query_variant, gene.strand)];
    const others = site.differ.filter((name) => name !== allele.allele_name);
    return [
      el('b', { text: isReference(cell) ? `${allele.allele_name} has the reference base ${to} here` : `${allele.allele_name} differs here: ${from} to ${to}` }),
      where,
      el('span', {}, badge(cell.verdict), ' ', cell.verdict === 'supported' ? [] : chips(cell.filters)),
      carriers(cell),
      isReference(cell)
        ? el('span', { class: 'muted', text: `Judged here because ${others.length === 1 ? `${others[0]} differs` : `${others.length} alleles of the gene differ (${others.slice(0, 3).join(', ')}${others.length > 3 ? ', …' : ''})`} at this position.` })
        : others.length ? el('span', { class: 'muted', text: `${plural(others.length, 'other allele')} of the gene ${others.length === 1 ? 'differs' : 'differ'} here too.` }) : null,
    ];
  };

  const cellOf = (allele, site, row, col) => {
    const cell = gene.cells.get(allele.allele_name)?.get(site.pos);
    if (!cell) {
      const kind = unjudged(allele.allele_name, site);
      return el('td', { class: `pos-cell pos-${kind}`, 'data-row': row, 'data-col': col, 'aria-label': kind === 'uncovered' ? 'not covered' : 'changed by an insertion or deletion' }, kind === 'uncovered' ? '' : '–');
    }
    const base = inGene(cell.query_variant, gene.strand);
    return el('td', { class: `pos-cell ${isReference(cell) ? 'pos-same' : 'pos-differs'} v-${cell.verdict}`, 'data-row': row, 'data-col': col,
      'aria-label': `${base}, ${isReference(cell) ? 'reference base' : 'difference'}, ${(VERDICTS[cell.verdict] || { label: cell.verdict }).label.toLowerCase()}` }, base);
  };
  const body = alleles.map((allele, row) => el('tr', { class: allele.allele_name === current ? 'current' : '' },
    el('th', { scope: 'row' },
      el('i', { class: `aln-verdict v-${allele.verdict}`, title: (VERDICTS[allele.verdict] || { label: '' }).label, 'aria-hidden': 'true' }),
      allele.allele_name,
      el('span', { class: 'sr', text: `, ${(VERDICTS[allele.verdict] || { label: allele.verdict }).label}` })),
    sites.map((site, col) => cellOf(allele, site, row, col))));
  const table = el('table', { class: 'positions' },
    el('caption', { class: 'sr', text: `Every allele of ${geneName} at every position where one of them differs from the reference genome` }),
    el('thead', {},
      el('tr', { class: 'pos-ids' }, el('th', { scope: 'col', text: 'rsID' }),
        sites.map((site) => el('th', { scope: 'col' }, given(site.rsid)
          ? el('a', { href: `https://www.ncbi.nlm.nih.gov/snp/${site.rsid}`, target: '_blank', rel: 'noopener', text: site.rsid })
          : el('span', { class: 'muted', text: 'no rsID' })))),
      el('tr', { class: 'pos-numbers' }, el('th', { scope: 'row', text: 'position in the allele' }), sites.map((site) => el('td', { text: site.number }))),
      el('tr', { class: 'pos-reference' }, el('th', { scope: 'row', text: 'reference genome' }), sites.map((site) => el('td', { class: 'pos-cell', text: inGene(site.reference, gene.strand) })))),
    el('tbody', {}, body));

  const frame = el('div', { class: 'pos-grid', tabindex: '0', role: 'group', 'aria-label': `${plural(alleles.length, 'allele')} of ${geneName} at ${plural(sites.length, 'variable position')}. Use the arrow keys to move from base to base.` }, table);
  const at = { row: -1, col: -1 };
  // The page scrolled under the explanation: it no longer points at its
  // base. Not so when the keyboard brought the base into view itself.
  let brought = 0;
  function scrolled(event) {
    if (event.target !== frame && performance.now() > brought + 300) leave();
  }
  const leave = () => {
    Object.assign(at, { row: -1, col: -1 });
    tip.hidden = true;
    window.removeEventListener('scroll', scrolled, true);
    for (const marked of table.querySelectorAll('.over')) marked.classList.remove('over');
  };
  // Leaving the grid closes the explanation; the button is there for a
  // screen that is touched, where nothing is ever left.
  const close = el('button', { type: 'button', class: 'tip-close', 'aria-label': 'Close', title: 'Close', text: '×', onclick: leave });
  // The explanation stays with its base while the grid scrolls, and goes
  // when the base leaves the part of the grid on display.
  const place = () => {
    if (at.row < 0) return;
    const box = table.tBodies[0].rows[at.row].cells[at.col + 1].getBoundingClientRect();
    const [view, head] = [frame.getBoundingClientRect(), table.tHead.getBoundingClientRect()];
    if (box.bottom <= head.bottom || box.top >= view.bottom || box.right <= view.left || box.left >= view.right) { leave(); return; }
    // Measured at the left edge, where nothing narrows it.
    tip.style.left = '8px';
    const left = Math.min(Math.max(8, box.left + box.width / 2 - tip.offsetWidth / 2), window.innerWidth - tip.offsetWidth - 8);
    tip.style.left = `${Math.max(8, left)}px`;
    tip.style.top = box.bottom + 8 + tip.offsetHeight < window.innerHeight ? `${box.bottom + 8}px` : `${Math.max(8, box.top - 8 - tip.offsetHeight)}px`;
  };
  const point = (row, col, scroll) => {
    if (row < 0 || col < 0 || row >= alleles.length || col >= sites.length) return;
    if (row === at.row && col === at.col) return;
    Object.assign(at, { row, col });
    for (const marked of table.querySelectorAll('.over')) marked.classList.remove('over');
    const target = table.tBodies[0].rows[row].cells[col + 1];
    target.classList.add('over');
    table.tHead.rows[0].cells[col + 1].classList.add('over');
    tip.replaceChildren(close, ...describe(alleles[row], sites[col]).filter(Boolean));
    tip.hidden = false;
    window.addEventListener('scroll', scrolled, { capture: true, passive: true });
    if (scroll) {
      // Clear of the head and of the names, which stay in place.
      brought = performance.now();
      Object.assign(target.style, { scrollMarginTop: `${table.tHead.offsetHeight + 4}px`, scrollMarginLeft: `${target.parentElement.cells[0].offsetWidth + 4}px` });
      target.scrollIntoView({ block: 'nearest', inline: 'nearest' });
    }
    place();
  };
  table.addEventListener('mousemove', (event) => {
    const target = event.target.closest('td[data-row]');
    if (target) point(Number(target.dataset.row), Number(target.dataset.col), false);
    else leave();
  });
  // Wherever the pointer goes when it leaves the grid, the explanation goes too.
  for (const type of ['mouseleave', 'pointerleave', 'pointercancel']) frame.addEventListener(type, leave);
  frame.addEventListener('blur', leave);
  frame.addEventListener('scroll', () => { if (document.activeElement !== frame) leave(); else place(); });
  frame.addEventListener('keydown', (event) => {
    if (event.key === 'Escape') return leave();
    const step = { ArrowRight: [0, 1], ArrowLeft: [0, -1], ArrowDown: [1, 0], ArrowUp: [-1, 0] }[event.key];
    if (!step) return undefined;
    event.preventDefault();
    const start = Math.max(0, alleles.findIndex((a) => a.allele_name === current));
    const [row, col] = at.row < 0 ? [start, 0] : [at.row + step[0], at.col + step[1]];
    return point(Math.min(Math.max(row, 0), alleles.length - 1), Math.min(Math.max(col, 0), sites.length - 1), true);
  });

  const key = (cls, words) => el('span', { class: 'key' }, el('b', { class: `pos-cell ${cls}`, text: 'A' }), ` ${words}`);
  const verdicts = new Set([...gene.cells.values()].flatMap((cells) => [...cells.values()].map((cell) => cell.verdict)));
  const help = el('span', { class: 'help-text' },
    el('span', { text: `Each column is a position where at least one allele of ${geneName} differs from the reference genome by a single base. Each row is an allele, read in the direction of the gene.` }),
    el('span', { text: 'Every allele is judged at every one of these positions. Where it differs, its own base is looked up in the population data. Where it does not, the reference base is looked up in the same way: if an allele of this gene is right to differ here, then an allele that keeps the reference base makes a claim too, and that claim is checked.' }),
    el('span', { text: 'A filled letter is a difference, a pale letter a reference base. The colour is the verdict of that base. An empty place is not covered by the allele; a dash is a base changed by an insertion or deletion, which is judged in the table of the allele.' }),
    el('span', { text: 'Point at a base for the populations that carry it. With the keyboard, use the arrow keys.' }));
  return el('div', { class: 'pos' },
    el('p', { class: 'legend' },
      key('pos-differs v-supported', 'difference from the reference'),
      key('pos-same v-supported', 'reference base, judged because another allele differs'),
      verdicts.has('inconclusive') ? key('pos-differs v-inconclusive', 'inconclusive') : null,
      verdicts.has('needs_confirmation') ? key('pos-differs v-needs_confirmation', 'needs confirmation') : null,
      verdicts.has('not_assessed') ? key('pos-differs v-not_assessed', 'no population data') : null,
      hint('How to read this', help)),
    frame, tip);
}

/** The variable positions of a gene behind a line that says how many
 *  there are: shown under the name of the gene in the list of alleles. */
export function positionsFold(geneName) {
  const summary = positionsSummary(geneName);
  if (!summary) return null;
  const fold = el('details', { class: 'gene-positions' }, el('summary', {}, el('span', { text: summary })));
  // Built when first opened: a full V set has a grid for every gene.
  fold.addEventListener('toggle', () => {
    if (fold.open && fold.childElementCount === 1) fold.append(positionsGrid(geneName));
  });
  return fold;
}
