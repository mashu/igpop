// The genome at a glance: the chromosomes with the receptor loci, and the
// genes of the gene list inside one locus, coloured by how they got their
// place.

import { el, hint, svg } from './dom.js?v=BUILD';
import { names } from './names.js?v=BUILD';

const rowsOf = (text) => text.split('\n').filter((l) => l.trim() && !l.startsWith('#')).slice(1).map((l) => l.split('\t'));
const bare = (contig) => String(contig).replace(/^chr/, '');
const key = (gene) => gene.replace(/\//g, '').toUpperCase();

/** The tables of one build: chromosomes, loci, GENCODE genes. */
function tablesOf(build) {
  const t = names.tables;
  if (!t) return null;
  return {
    chromosomes: rowsOf(t.chromosomes).filter((r) => r[0] === build).map(([, name, length, c0, c1]) => ({ name: bare(name), length: Number(length), centromere: [Number(c0), Number(c1)] })),
    loci: rowsOf(t.loci).filter((r) => r[1] === build).map(([name, , contig, start, end]) => ({ name, contig: bare(contig), start: Number(start), end: Number(end) })),
    gencode: rowsOf(t.gencode).filter((r) => r[1] === build).map(([gene, , contig, start, end, strand, locus, kind]) => ({ gene, contig: bare(contig), start: Number(start), end: Number(end), strand, locus, kind })),
  };
}

const ORIGIN = {
  list: { name: 'in the list', help: 'The gene list gives this place: the built-in list, or yours.' },
  found: { name: 'found by sequence', help: 'igpop found the place from the sequences of the gene: one place fits clearly best.' },
  chosen: { name: 'chosen by you', help: 'The search found several places, or could not tell; you chose this one.' },
  open: { name: 'a place to choose from', help: 'The search found several places that fit about equally well, or could not tell the place from the sequence. Choose one below the picture.' },
  other: { name: 'other known genes', help: 'Genes that GENCODE places in this locus and that your file does not name; for orientation.' },
};

/** Which locus to show first: the one with most genes of the file. */
function defaultLocus(loci, marks) {
  let best = null;
  for (const locus of loci) {
    const n = marks.filter((m) => m.contig === locus.contig && m.start <= locus.end && m.end >= locus.start).length;
    if (n && (!best || n > best.n)) best = { name: locus.name, n };
  }
  return best ? best.name : null;
}

/** What to draw for the genes of the file: their places in the list, and
 *  the open places of genes still to choose. */
function marksOf(build) {
  const named = new Set(names.alleles.map((a) => a.gene));
  const rows = (names.rows || (names.builtin.coords ? rowsOf(names.builtin.coords).map(([gene, b, contig, start, end, strand]) => ({ gene, build: b, contig, start: Number(start), end: Number(end), strand })) : []));
  const marks = rows.filter((r) => r.build === build && named.has(r.gene)).map((r) => ({
    gene: r.gene, contig: bare(r.contig), start: r.start, end: r.end, strand: r.strand,
    origin: names.source === 'search' ? (names.origin[r.gene] || 'found') : 'list',
  }));
  if (names.source === 'search' && names.found && names.found.build === build) {
    for (const f of names.found.found) {
      if (f.outcome === 'placed' || names.chosen[f.gene]) continue;
      for (const p of f.places) marks.push({ gene: f.gene, contig: bare(p.contig), start: p.start, end: p.end, strand: p.strand, origin: 'open', differences: p.differences });
    }
  }
  return marks;
}

/** The chromosomes, with the loci as bands that can be clicked. */
function genomeRow(t, marks, focus, onFocus) {
  const W = 700;
  const top = 14;
  const tall = 118;
  const longest = Math.max(...t.chromosomes.map((c) => c.length));
  const withLoci = new Set(t.loci.map((l) => l.contig));
  // Chromosomes that hold a locus get room for its name.
  const slots = t.chromosomes.map((c) => 15 + (withLoci.has(c.name) ? 46 : 0));
  const scale = (W - 20) / slots.reduce((a, b) => a + b, 0);
  const picture = svg('svg', { viewBox: `0 0 ${W} ${top + tall + 22}`, class: 'genome', role: 'group', 'aria-label': 'The chromosomes and the receptor loci on them' });
  let x = 10;
  t.chromosomes.forEach((c, i) => {
    const cx = x + 6;
    const y = (p) => top + (p / longest) * tall;
    const [c0, c1] = c.centromere;
    const arm = (from, to) => svg('rect', { x: cx - 4, y: y(from), width: 8, height: Math.max(1, y(to) - y(from)), rx: 4, class: 'arm' });
    const group = svg('g', { class: 'chromosome' });
    group.append(svg('title', {}, `chromosome ${c.name}, ${(c.length / 1e6).toFixed(0)} Mb`));
    if (c0 > 1) group.append(arm(0, c0));
    group.append(arm(c1 || 0, c.length));
    group.append(svg('text', { x: cx, y: top + tall + 14, class: 'chr-name', 'text-anchor': 'middle' }, c.name));
    picture.append(group);
    for (const locus of t.loci.filter((l) => l.contig === c.name)) {
      const mine = marks.filter((m) => m.contig === c.name && m.start <= locus.end && m.end >= locus.start);
      const at = (y(locus.start) + y(locus.end)) / 2;
      const button = svg('g', { class: `locus${mine.length ? ' used' : ''}${locus.name === focus ? ' on' : ''}`, role: 'button', tabindex: '0', 'aria-pressed': String(locus.name === focus), 'aria-label': `Show the ${locus.name} locus` });
      button.append(svg('title', {}, `${locus.name}: chromosome ${c.name}, ${(locus.start / 1e6).toFixed(2)}–${(locus.end / 1e6).toFixed(2)} Mb; ${mine.length ? `${new Set(mine.map((m) => m.gene)).size} genes of your file` : 'no genes of your file'}. Click to show it.`));
      button.append(svg('rect', { x: cx - 7, y: Math.min(y(locus.start), at - 2.5), width: 14, height: Math.max(5, y(locus.end) - y(locus.start)), rx: 2, class: 'band' }));
      button.append(svg('line', { x1: cx + 8, x2: cx + 13, y1: at, y2: at, class: 'locus-lead' }));
      button.append(svg('text', { x: cx + 15, y: at + 3.5, class: 'locus-name' }, locus.name));
      const go = () => onFocus(locus.name);
      button.addEventListener('click', go);
      button.addEventListener('keydown', (event) => { if (event.key === 'Enter' || event.key === ' ') { event.preventDefault(); go(); } });
      picture.append(button);
    }
    x += slots[i] * scale;
  });
  return picture;
}

/** One locus: the genes of the file as marks on its axis, with the other
 *  known genes behind them. */
function locusView(t, marks, focus) {
  const locus = t.loci.find((l) => l.name === focus);
  if (!locus) return null;
  const W = 700;
  const [x0, x1] = [20, W - 20];
  const xOf = (p) => x0 + ((p - locus.start) / (locus.end - locus.start)) * (x1 - x0);
  const inside = (m) => m.contig === locus.contig && m.start <= locus.end && m.end >= locus.start;
  const mine = marks.filter(inside);
  const named = new Set(mine.map((m) => key(m.gene)));
  const others = t.gencode.filter((g) => g.contig === locus.contig && g.start <= locus.end && g.end >= locus.start && !named.has(key(g.gene.replace(/_ex\d+$/, ''))));
  const ROW = { other: 34, mine: 74 };
  const H = 122;
  const picture = svg('svg', { viewBox: `0 0 ${W} ${H}`, class: 'locus-view', role: 'img', 'aria-label': `The ${locus.name} locus with ${new Set(mine.map((m) => m.gene)).size} genes of your file` });
  // The axis, in megabases.
  picture.append(svg('line', { x1: x0, x2: x1, y1: H - 26, y2: H - 26, class: 'axis' }));
  const span = locus.end - locus.start;
  const step = [0.05e6, 0.1e6, 0.2e6, 0.25e6, 0.5e6].find((s) => span / s <= 8) || 1e6;
  for (let p = Math.ceil(locus.start / step) * step; p <= locus.end; p += step) {
    picture.append(svg('line', { x1: xOf(p), x2: xOf(p), y1: H - 26, y2: H - 22, class: 'axis' }));
    picture.append(svg('text', { x: xOf(p), y: H - 12, class: 'tick', 'text-anchor': 'middle' }, `${(p / 1e6).toFixed(2)}`));
  }
  picture.append(svg('text', { x: x1, y: H - 1, class: 'tick', 'text-anchor': 'end' }, `chromosome ${locus.contig}, Mb`));
  picture.append(svg('text', { x: x0, y: ROW.other - 18, class: 'row-name' }, 'other known genes'));
  picture.append(svg('text', { x: x0, y: ROW.mine - 18, class: 'row-name' }, 'genes of your file'));
  for (const g of others) {
    const tick = svg('line', { x1: xOf(g.start), x2: xOf(g.start), y1: ROW.other - 10, y2: ROW.other + 6, class: 'gene other' });
    tick.append(svg('title', {}, `${g.gene} (GENCODE): ${locus.contig}:${g.start.toLocaleString('en')}-${g.end.toLocaleString('en')}, strand ${g.strand}`));
    picture.append(tick);
  }
  // Open places first, so that the genes with a place are drawn over them.
  for (const m of [...mine].sort((a, b) => (a.origin === 'open') - (b.origin === 'open')).reverse()) {
    const x = xOf((m.start + m.end) / 2);
    const tick = svg('g', { class: `gene ${m.origin}` });
    tick.append(svg('title', {}, `${m.gene}: ${locus.contig}:${m.start.toLocaleString('en')}-${m.end.toLocaleString('en')}, strand ${m.strand}; ${ORIGIN[m.origin].name}${m.differences != null ? `, ${m.differences} ${m.differences === 1 ? 'difference' : 'differences'}` : ''}`));
    tick.append(m.origin === 'open'
      ? svg('rect', { x: x - 2.5, y: ROW.mine - 10, width: 5, height: 16, rx: 1.5, class: 'gmark' })
      : svg('line', { x1: x, x2: x, y1: ROW.mine - 11, y2: ROW.mine + 7, class: 'gmark' }));
    picture.append(tick);
  }
  return picture;
}

/** The legend of the locus view: one entry per kind of mark it shows. */
function legend(marks, hasOthers) {
  const kinds = [...new Set(marks.map((m) => m.origin))];
  if (hasOthers) kinds.push('other');
  const order = ['list', 'found', 'chosen', 'open', 'other'];
  return el('p', { class: 'legend genome-key' },
    order.filter((k) => kinds.includes(k)).map((k) => el('span', { class: 'key', title: ORIGIN[k].help }, el('i', { class: `swatch g-${k}` }), ` ${ORIGIN[k].name}`)),
    hint('How to read the picture', el('span', { class: 'help-text' },
      el('span', { text: 'Above, the chromosomes of the reference genome, to scale, with the receptor loci igpop knows (IGH, IGK, IGL, TRA/TRD, TRB, TRG). A locus in colour holds genes of your file; click a locus to show it below.' }),
      el('span', { text: 'Below, the locus itself. Each mark in the lower row is a gene of your file, at the place the gene list gives it, coloured by where that place came from. Marks in the upper row are the other genes GENCODE places there. Point at a mark for its name and position.' }),
      ...order.filter((k) => kinds.includes(k)).map((k) => el('span', { text: `${ORIGIN[k].name[0].toUpperCase()}${ORIGIN[k].name.slice(1)}: ${ORIGIN[k].help}` })))));
}

/** The whole picture for the build of the run; `state.focus` is the locus
 *  on display, kept between drawings once the user has picked it
 *  (`state.picked`). */
export function genomePicture(build, state, redraw) {
  const t = tablesOf(build);
  if (!t || !t.chromosomes.length) return null;
  const marks = marksOf(build);
  // The locus the user clicked stays on display; otherwise the one with
  // most genes of the file.
  if (!state.picked || !t.loci.some((l) => l.name === state.focus)) state.focus = defaultLocus(t.loci, marks) || t.loci[0].name;
  const onFocus = (name) => { Object.assign(state, { focus: name, picked: true }); redraw(); };
  const locus = t.loci.find((l) => l.name === state.focus);
  const mine = marks.filter((m) => m.contig === locus.contig && m.start <= locus.end && m.end >= locus.start);
  const elsewhere = new Set(marks.filter((m) => !t.loci.some((l) => m.contig === l.contig && m.start <= l.end && m.end >= l.start)).map((m) => m.gene));
  return el('figure', { class: 'genome-figure' },
    genomeRow(t, marks, state.focus, onFocus),
    el('figcaption', { class: 'genome-caption' },
      el('b', { text: `${locus.name}` }), ` on chromosome ${locus.contig}, ${(locus.start / 1e6).toFixed(2)}–${(locus.end / 1e6).toFixed(2)} Mb (${build}): `,
      `${new Set(mine.map((m) => m.gene)).size} genes of your file`,
      elsewhere.size ? el('span', { class: 'muted', text: `; outside the loci: ${[...elsewhere].slice(0, 6).join(', ')}${elsewhere.size > 6 ? ', …' : ''}` }) : null),
    legend(mine, true),
    el('div', { class: 'scroll' }, locusView(t, marks, state.focus)));
}
