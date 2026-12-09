// The alleles of a gene as one table: an allele in every row, and in the
// columns every position where one of them differs from the reference
// genome by one base. An allele is judged at each of them: by its own
// base where it differs, by the reference base where it does not. A row
// opens to show everything about its allele. The judged bases come from
// positions.tsv, one row per base.

import { el, hint, keepWidth, plural } from './dom.js?v=BUILD';
import { state } from './state.js?v=BUILD';
import { given, parseBlock, parseTSV } from './tsv.js?v=BUILD';
import { populations, supportFrom } from './populations.js?v=BUILD';
import { branches } from './tree.js?v=BUILD';
import { barWidth, supportFoot } from './variants.js?v=BUILD';
import { VERDICTS, badge, chips, shareText } from './words.js?v=BUILD';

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
 *  own, so the study with the highest frequency stands for it. `more`
 *  stands between these lines and what they come to. */
function carriers(cell, more = null) {
  const lines = [];
  const without = [];
  const line = (name, ac, an, estimated, cls = '') => lines.push(
    el('span', { class: `tip-name ${cls}`, text: name }),
    el('span', { class: 'tip-track' }, el('i', { style: `width:${barWidth(ac / an)}` })),
    el('span', { class: 'tip-count', text: `${estimated ? '~' : ''}${ac.toLocaleString('en')} of ${an.toLocaleString('en')}` }),
    el('span', { class: 'tip-share', text: shareText(ac, an, estimated) }));
  // The population that gives the base its support is marked: the whole
  // dataset if it is one population, otherwise a line of its own.
  const support = supportFrom(cell);
  for (const from of populations(cell)) {
    const best = from.rows.reduce((top, row) => (row.an && row.ac / row.an > top.ac / top.an ? row : top), { ac: 0, an: 1 });
    const [name, ac, an] = from.total ? [from.source, from.total.ac, from.total.an] : [`${from.source}: ${best.name}`, best.ac, best.an];
    if (!(ac > 0)) { without.push(from.source); continue; }
    const mine = support && support.source === from.source ? from.rows.find((row) => row.name === support.group) : null;
    const whole = mine && mine.ac === ac && mine.an === an;
    line(name, ac, an, !from.total, whole ? 'tip-best' : '');
    if (mine && !whole) line(mine.name, mine.ac, mine.an, mine.estimated, 'tip-best tip-sub');
  }
  return el('span', { class: 'people-tip' },
    lines.length ? el('span', { class: 'tip-rows' },
      ['', '', 'carry it, of examined', 'observed'].map((text) => el('span', { class: 'tip-col', text })), lines) : el('span', { text: cell.verdict === 'not_assessed' ? 'No population data could be read for this position.' : 'No dataset has seen this base at this position.' }),
    without.length && lines.length ? el('span', { class: 'tip-none', text: `Not seen in: ${without.join('; ')}.` }) : null,
    lines.length ? el('span', { class: 'tip-none', text: 'Observed: chromosomes that carry this base, of those examined. Bars run from 0.0001% to 100% in steps of ten; the line marks 1%.' }) : null,
    more,
    supportFoot(cell));
}

/** A base in the groups of one dataset: the first dataset of the run
 *  that counts its groups, which is the 1000 Genomes Project with its
 *  continental groups. Null if no dataset has such counts. */
function byGroup(cell) {
  const from = populations(cell).find((dataset) => dataset.total && dataset.rows.filter((row) => row.an > 0).length > 1);
  if (!from) return null;
  return el('span', { class: 'tip-source' },
    el('span', { class: 'tip-none', text: `By group, ${from.source}` }),
    el('span', { class: 'tip-rows' }, from.rows.filter((row) => row.an > 0).flatMap((row) => [
      el('span', { class: 'tip-name', text: row.name }),
      el('span', { class: 'tip-track' }, row.ac > 0 ? el('i', { class: `a-${row.ancestry}`, style: `width:${barWidth(row.ac / row.an)}` }) : null),
      el('span', { class: 'tip-count', text: `${row.ac.toLocaleString('en')} of ${row.an.toLocaleString('en')}` }),
      el('span', { class: 'tip-share', text: shareText(row.ac, row.an) }),
    ])));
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

/** What the cells of the table mean, shown once above the genes. */
export function gridLegend() {
  const verdicts = new Set([...state.genes.values()].flatMap((gene) => [...gene.cells.values()].flatMap((cells) => [...cells.values()].map((cell) => cell.verdict))));
  if (!verdicts.size) return null;
  const key = (cls, words) => el('span', { class: 'key' }, el('b', { class: `pos-cell ${cls}`, text: 'A' }), ` ${words}`);
  const help = el('span', { class: 'help-text' },
    el('span', { text: 'Each table is a gene. Each row is an allele, read in the direction of the gene; each column is a position where at least one allele of the gene differs from the reference genome by a single base.' }),
    el('span', { text: 'Every allele is judged at every one of these positions. Where it differs, its own base is looked up in the population data. Where it does not, the reference base is looked up in the same way: if an allele of this gene is right to differ here, then an allele that keeps the reference base makes a claim too, and that claim is checked.' }),
    el('span', { text: 'A filled letter is a difference, a pale letter a reference base. The colour is the verdict of that base, and an allele takes the verdict of its weakest base. An empty place is not covered by the allele; a dash is a base changed by an insertion or deletion, which is listed when you open the allele.' }),
    el('span', { text: 'Point at a base for the populations that carry it, or at an rsID for the variant as a whole. Select an allele to open everything about it: why it has its verdict, each difference with its evidence, the haplotype check and the alignment. The tick before a name puts the allele into your final table or takes it out.' }));
  return el('p', { class: 'legend pos-legend' },
    key('pos-differs v-supported', 'difference from the reference'),
    key('pos-same v-supported', 'reference base, judged because another allele differs'),
    verdicts.has('inconclusive') ? key('pos-differs v-inconclusive', 'inconclusive') : null,
    verdicts.has('needs_confirmation') ? key('pos-differs v-needs_confirmation', 'needs confirmation') : null,
    verdicts.has('not_assessed') ? key('pos-differs v-not_assessed', 'no population data') : null,
    hint('How to read the tables', help));
}

/** A table of alleles: one row each, and, for the alleles of one gene,
 *  a judged base in every cell of its variable positions. A row opens to
 *  the details of its allele. `geneName` is null for alleles of several
 *  genes, which share no positions. `parts` says what a row holds beyond
 *  its name and its bases:
 *    tick(allele)    the control before the name
 *    out(allele)     whether the row is shown as left out
 *    status(allele)  what follows the name: the verdict in words
 *    notes(allele)   what follows the bases
 *    detail(allele)  the content of the opened row
 *    opened          the names of the rows that are open, kept up to date
 *  `drawn` is a tree whose leaves are the rows, from the first down:
 *  its lines and its joins, with the alleles of a join by name (see
 *  tree.js). It is then drawn before the names. */
export function alleleTable(geneName, alleles, parts, drawn = null) {
  const lines = drawn ? drawn.lines : null;
  const gene = geneName ? state.genes.get(geneName) : null;
  const sites = gene ? gene.order : [];
  // The alignment says what an allele has where it has no judged base:
  // nothing (not covered) or a missing base (inside a deletion).
  const block = sites.length ? state.alignments.get(geneName) : null;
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
        el('span', { text: kind === 'deleted' ? 'This base is missing from the allele. The deletion is judged as a whole: open the allele to see it.'
          : kind === 'uncovered' ? 'The allele does not reach this position, so it is not judged here.'
            : 'The allele is changed here by an insertion or deletion: open the allele to see it.' })];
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

  // A variable position as a whole, for its rsID in the heading: every
  // base that alleles of the gene carry there in place of the reference
  // base, with the datasets and the groups of people that carry it.
  const describeSite = (site) => {
    const carried = new Map();
    for (const name of site.differ) {
      const cell = gene.cells.get(name)?.get(site.pos);
      if (!cell || isReference(cell)) continue;
      if (!carried.has(cell.query_variant)) carried.set(cell.query_variant, { cell, names: [] });
      carried.get(cell.query_variant).names.push(name);
    }
    const from = inGene(site.reference, gene.strand);
    const any = [...carried.values()][0];
    return [
      el('b', { text: given(site.rsid) ? site.rsid : 'A position without an rsID' }),
      el('span', { class: 'muted', text: `base ${site.number} of the alleles${any ? `, ${any.cell.build || state.build} ${any.cell.contig}:${site.pos.toLocaleString('en')}` : ''}; the reference genome has ${from}` }),
      ...[...carried].flatMap(([base, { cell, names }]) => [
        el('span', {}, el('b', { text: `${from} to ${inGene(base, gene.strand)}` }), ` in ${plural(names.length, 'allele')} of the gene: ${names.slice(0, 3).join(', ')}${names.length > 3 ? ', …' : ''} `, badge(cell.verdict)),
        carriers(cell, byGroup(cell)),
      ]),
    ];
  };

  // A join of the tree: how far the alleles of its two branches are from
  // each other, counted in variable positions of the gene.
  const describeJoin = (join) => {
    const list = (names) => `${names.slice(0, 3).join(', ')}${names.length > 3 ? ` and ${names.length - 3} more` : ''}`;
    const positions = (n) => `${n === 1 ? '1 position' : `${n} positions`}`;
    const of = `of the ${sites.length} at which the alleles of ${geneName} vary`;
    const pair = join.left.length === 1 && join.right.length === 1;
    const far = join.least === join.most
      ? positions(join.most)
      : `${Number(join.mean.toFixed(1))} positions on average (between ${join.least} and ${join.most})`;
    return [
      el('b', { text: pair ? `${join.left[0]} and ${join.right[0]}` : `Two branches: ${plural(join.left.length, 'allele')} and ${plural(join.right.length, 'allele')}` }),
      pair ? null : el('span', { class: 'muted', text: `${list(join.left)}; ${list(join.right)}` }),
      el('span', {}, pair
        ? (join.most ? ['differ at ', el('b', { text: positions(join.most) }), ` ${of}.`] : `have the same base at all ${sites.length} positions at which the alleles of ${geneName} vary.`)
        : ['An allele of one differs from an allele of the other at ', el('b', { text: far }), ` ${of}.`]),
      el('span', { class: 'muted', text: 'Branches that join further to the left are further apart.' }),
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

  // A row, and under it the row that holds its details once it is opened.
  const span = sites.length + 3;
  const rows = alleles.map((allele, row) => {
    const name = el('button', { type: 'button', class: 'pos-name', 'aria-expanded': 'false', title: 'Show everything about this allele' },
      el('span', { text: allele.allele_name }));
    const cells = sites.map((site, col) => cellOf(allele, site, row, col));
    const line = el('tr', { class: `pos-row v-${allele.verdict}${parts.out(allele) ? ' out' : ''}`, 'data-allele': allele.allele_name },
      lines ? branches(lines, row) : null,
      el('th', { scope: 'row', class: 'pos-label' }, el('span', { class: 'pos-lead' }, parts.tick(allele), name)),
      el('td', { class: 'pos-status' }, parts.status(allele)),
      cells,
      el('td', { class: 'pos-notes' }, parts.notes(allele)));
    const body = el('div', { class: 'pos-detail-body' });
    const detail = el('tr', { class: `pos-detail v-${allele.verdict}`, hidden: true }, lines ? branches(lines, row + 1, true) : null, el('td', { colspan: span }, body));
    return { allele, line, name, cells, body, detail };
  });
  const toggle = (row, open = rows[row].detail.hidden) => {
    const { allele, line, name, body, detail } = rows[row];
    // Built when first opened: a full V set has hundreds of alleles.
    if (open && !body.childElementCount) body.append(...parts.detail(allele));
    detail.hidden = !open;
    line.classList.toggle('open', open);
    name.setAttribute('aria-expanded', String(open));
    if (open) parts.opened.add(allele.allele_name); else parts.opened.delete(allele.allele_name);
  };
  rows.forEach((row, index) => { if (parts.opened.has(row.allele.allele_name)) toggle(index, true); });

  const lead = () => (lines ? el('td') : null);
  const table = el('table', { class: `positions${sites.length ? '' : ' no-sites'}${lines ? ' with-tree' : ''}` },
    el('caption', { class: 'sr', text: geneName && sites.length
      ? `Every allele of ${geneName} at every position where one of them differs from the reference genome`
      : 'Alleles, with their verdicts' }),
    sites.length ? el('thead', {},
      el('tr', { class: 'pos-ids' }, lead(), el('th', { scope: 'col', class: 'pos-label', colspan: 2, text: 'rsID' }),
        sites.map((site, col) => el('th', { scope: 'col', 'data-site': col }, given(site.rsid)
          ? el('a', { href: `https://www.ncbi.nlm.nih.gov/snp/${site.rsid}`, target: '_blank', rel: 'noopener', text: site.rsid })
          : el('span', { class: 'muted', text: 'no rsID' }))), el('td')),
      el('tr', { class: 'pos-numbers' }, lead(), el('th', { scope: 'row', class: 'pos-label', colspan: 2, text: 'position in the allele' }), sites.map((site) => el('td', { text: site.number })), el('td')),
      el('tr', { class: 'pos-reference' }, lead(), el('th', { scope: 'row', class: 'pos-label', colspan: 2, text: 'reference genome' }), sites.map((site) => el('td', { class: 'pos-cell', text: inGene(site.reference, gene.strand) })), el('td'))) : null,
    el('tbody', {}, rows.flatMap((row) => [row.line, row.detail])));

  const frame = el('div', { class: 'pos-grid', tabindex: sites.length ? '0' : null, role: 'group',
    'aria-label': sites.length ? `${plural(alleles.length, 'allele')} of ${geneName} at ${plural(sites.length, 'variable position')}. Use the arrow keys to move from base to base, and Enter to open the allele.` : plural(alleles.length, 'allele') }, table);
  // An opened row is as wide as the part of the table on display.
  keepWidth(frame);
  // Where the explanation stands: a base of an allele, or the heading
  // of a position (HEAD), which explains the position as a whole.
  const HEAD = -2;
  // A join of the tree (JOIN) is explained where the pointer found it.
  const JOIN = -3;
  const at = { row: -1, col: -1, box: null };
  const heading = (col) => table.tHead.rows[0].cells[col + (lines ? 2 : 1)];
  const anchor = () => (at.row === HEAD ? heading(at.col) : rows[at.row].cells[at.col]);
  const unmark = () => {
    for (const marked of table.querySelectorAll('.over, .on, .in-join')) marked.classList.remove('over', 'on', 'in-join');
  };
  // Scrolling moves the base away from under the pointer, and the
  // explanation goes. Not so for a base reached with the keyboard, which
  // scrolls it into view itself: there the explanation follows its base.
  let byKey = false;
  function scrolled() {
    if (byKey) place(); else leave();
  }
  const leave = () => {
    Object.assign(at, { row: -1, col: -1, box: null });
    tip.hidden = true;
    window.removeEventListener('scroll', scrolled, true);
    unmark();
  };
  // Leaving the table closes the explanation; the button is there for a
  // screen that is touched, where nothing is ever left.
  const close = el('button', { type: 'button', class: 'tip-close', 'aria-label': 'Close', title: 'Close', text: '×', onclick: (event) => { event.stopPropagation(); leave(); } });
  // The explanation stays with its base while the table scrolls sideways,
  // and goes when the base leaves the part of the table on display.
  const place = () => {
    if (at.row === -1) return;
    if (at.row === JOIN) {
      // Beside the names, level with the pointer: the tree and the names
      // it marks stay in view.
      const names = rows[0].line.querySelector('.pos-label').getBoundingClientRect();
      tip.style.left = '8px';
      tip.style.left = `${Math.max(8, Math.min(names.right + 8, window.innerWidth - tip.offsetWidth - 8))}px`;
      tip.style.top = `${Math.max(8, Math.min(at.box.top - tip.offsetHeight / 2, window.innerHeight - tip.offsetHeight - 8))}px`;
      return;
    }
    const box = anchor().getBoundingClientRect();
    const view = frame.getBoundingClientRect();
    if (box.right <= view.left || box.left >= view.right || box.bottom <= 0 || box.top >= window.innerHeight) { leave(); return; }
    // Measured at the left edge, where nothing narrows it.
    tip.style.left = '8px';
    const left = Math.min(Math.max(8, box.left + box.width / 2 - tip.offsetWidth / 2), window.innerWidth - tip.offsetWidth - 8);
    tip.style.left = `${Math.max(8, left)}px`;
    tip.style.top = box.bottom + 8 + tip.offsetHeight < window.innerHeight ? `${box.bottom + 8}px` : `${Math.max(8, box.top - 8 - tip.offsetHeight)}px`;
  };
  const point = (row, col, scroll) => {
    if ((row < 0 && row !== HEAD) || col < 0 || row >= rows.length || col >= sites.length) return;
    if (row === at.row && col === at.col) return;
    Object.assign(at, { row, col });
    unmark();
    const target = anchor();
    target.classList.add('over');
    heading(col).classList.add('over');
    tip.replaceChildren(close, ...(row === HEAD ? describeSite(sites[col]) : describe(alleles[row], sites[col])).filter(Boolean));
    tip.hidden = false;
    window.addEventListener('scroll', scrolled, { capture: true, passive: true });
    byKey = scroll;
    if (scroll) {
      // Clear of the names, which stay in place.
      target.style.scrollMarginLeft = `${target.parentElement.querySelector('.pos-label').offsetWidth + 4}px`;
      target.scrollIntoView({ block: 'nearest', inline: 'nearest', behavior: 'instant' });
    }
    place();
  };
  // The join under the pointer: its lines stand out, the alleles of its
  // two branches are marked, and the explanation opens beside the pointer.
  const pointJoin = (k, event) => {
    if (at.row === JOIN && at.col === k) return;
    unmark();
    Object.assign(at, { row: JOIN, col: k, box: { top: event.clientY } });
    for (const line of table.querySelectorAll(`.pos-tree line[data-join="${k}"]:not(.hit)`)) line.classList.add('on');
    const members = new Set([...drawn.joins[k].left, ...drawn.joins[k].right]);
    rows.forEach((row, i) => { if (members.has(alleles[i].allele_name)) row.line.classList.add('in-join'); });
    tip.replaceChildren(close, ...describeJoin(drawn.joins[k]).filter(Boolean));
    tip.hidden = false;
    window.addEventListener('scroll', scrolled, { capture: true, passive: true });
    byKey = false;
    place();
  };
  // A page that scrolls under a resting pointer reports a move too: only
  // a pointer that really moved takes over from the keyboard.
  const pointer = { x: -1, y: -1 };
  table.addEventListener('mousemove', (event) => {
    const rested = event.clientX === pointer.x && event.clientY === pointer.y;
    Object.assign(pointer, { x: event.clientX, y: event.clientY });
    if (rested && byKey) return;
    const target = event.target.closest('td[data-row]');
    const head = event.target.closest('th[data-site]');
    const branch = drawn ? event.target.closest('line[data-join]') : null;
    if (branch) pointJoin(Number(branch.dataset.join), event);
    else if (target) point(Number(target.dataset.row), Number(target.dataset.col), false);
    else if (head) point(HEAD, Number(head.dataset.site), false);
    else leave();
  });
  // A row opens wherever it is selected, except on its own controls.
  table.addEventListener('click', (event) => {
    const line = event.target.closest('tr.pos-row');
    if (!line || event.target.closest('input, a, .hint, .pos-detail') || (event.target.closest('button') && !event.target.closest('.pos-name'))) return;
    leave();
    toggle(rows.findIndex((row) => row.line === line));
  });
  // Wherever the pointer goes when it leaves the table, the explanation goes too.
  for (const type of ['mouseleave', 'pointerleave', 'pointercancel']) frame.addEventListener(type, leave);
  frame.addEventListener('blur', leave);
  frame.addEventListener('keydown', (event) => {
    if (event.target !== frame || !sites.length) return undefined;
    if (event.key === 'Escape') return leave();
    if (event.key === 'Enter' && at.row >= 0) { const row = at.row; leave(); return toggle(row); }
    if (at.row === JOIN) leave();
    const step = { ArrowRight: [0, 1], ArrowLeft: [0, -1], ArrowDown: [1, 0], ArrowUp: [-1, 0] }[event.key];
    if (!step) return undefined;
    event.preventDefault();
    // Above the first allele is the heading of the position.
    const col = Math.min(Math.max(at.row === -1 ? 0 : at.col + step[1], 0), sites.length - 1);
    if (at.row === HEAD) return point(step[0] > 0 ? 0 : HEAD, col, true);
    if (at.row === 0 && step[0] < 0) return point(HEAD, col, true);
    const row = at.row === -1 ? 0 : at.row + step[0];
    return point(Math.min(Math.max(row, 0), rows.length - 1), col, true);
  });
  return el('div', { class: 'pos' }, frame, tip);
}
