// Alleles of a gene by likeness: how many of the gene's variable
// positions two alleles differ at, the tree that joins the most alike
// first, and whether the alleles fall into two groups far apart, as the
// alleles of two genes under one name would.

import { el } from './dom.js?v=BUILD';
import { state } from './state.js?v=BUILD';

/** For every two of `alleles`, the number of variable positions of the
 *  gene at which both are judged and have different bases. */
export function distances(geneName, alleles) {
  const gene = state.genes.get(geneName);
  const bases = alleles.map((allele) => gene?.cells.get(allele.allele_name) || new Map());
  return alleles.map((_, i) => alleles.map((__, j) => {
    let apart = 0;
    for (const [pos, cell] of bases[i]) {
      const other = bases[j].get(pos);
      if (other && other.query_variant !== cell.query_variant) apart += 1;
    }
    return apart;
  }));
}

/** Join what is closest, again and again, until one group is left.
 *  `between(a, b)` says how far two groups are apart, from the distances
 *  of their members. Returns the joins in the order they were made:
 *  { left, right, height }, where a number below `n` is a leaf and
 *  `n + k` the group made by join `k`. Of two groups to join, the one
 *  that holds the earlier leaf comes first. */
function join(matrix, between) {
  const n = matrix.length;
  let groups = matrix.map((_, i) => ({ id: i, members: [i] }));
  const joins = [];
  while (groups.length > 1) {
    let best = null;
    for (let a = 0; a < groups.length; a += 1) {
      for (let b = a + 1; b < groups.length; b += 1) {
        const far = between(groups[a].members, groups[b].members);
        if (!best || far < best.far) best = { a, b, far };
      }
    }
    const [first, second] = [groups[best.a], groups[best.b]].sort((x, y) => Math.min(...x.members) - Math.min(...y.members));
    joins.push({ left: first.id, right: second.id, height: best.far });
    groups = groups.filter((_, i) => i !== best.a && i !== best.b);
    groups.push({ id: n + joins.length - 1, members: [...first.members, ...second.members] });
  }
  return joins;
}

const mean = (matrix) => (a, b) => a.reduce((sum, i) => sum + b.reduce((s, j) => s + matrix[i][j], 0), 0) / (a.length * b.length);
const nearest = (matrix) => (a, b) => Math.min(...a.flatMap((i) => b.map((j) => matrix[i][j])));

/** The tree of `n` alleles from their distances: the order of its leaves
 *  from top to bottom, its lines, and its joins. Every leaf is one row
 *  tall (leaf `k` of the order has its middle at y = k + 0.5), and x runs
 *  from 0 at the root to 1 at the leaves. A line is [x1, y1, x2, y2, k],
 *  where `k` is the join it belongs to. A join is { left, right, mean,
 *  least, most }: the leaves of its two groups, and how many positions
 *  an allele of one is from an allele of the other. */
export function tree(matrix) {
  const n = matrix.length;
  const joins = join(matrix, mean(matrix));
  const top = Math.max(...joins.map((j) => j.height), 1e-9);
  const order = [];
  const walk = (id) => {
    if (id < n) { order.push(id); return; }
    walk(joins[id - n].left);
    walk(joins[id - n].right);
  };
  if (n) walk(n + joins.length - 1 >= n ? n + joins.length - 1 : 0);
  const row = new Map(order.map((leaf, k) => [leaf, k]));
  const lines = [];
  const place = (id) => {
    if (id < n) return { x: 1, y: row.get(id) + 0.5 };
    const { left, right, height } = joins[id - n];
    const [a, b] = [place(left), place(right)];
    const x = 1 - height / top;
    const k = id - n;
    lines.push([a.x, a.y, x, a.y, k], [b.x, b.y, x, b.y, k], [x, a.y, x, b.y, k]);
    return { x, y: (a.y + b.y) / 2 };
  };
  if (joins.length) place(n + joins.length - 1);
  const leaves = (id) => (id < n ? [id] : [...leaves(joins[id - n].left), ...leaves(joins[id - n].right)]);
  return {
    order,
    lines,
    joins: joins.map(({ left, right, height }) => {
      const [first, second] = [leaves(left), leaves(right)];
      const apart = first.flatMap((i) => second.map((j) => matrix[i][j]));
      return { left: first, right: second, mean: height, least: Math.min(...apart), most: Math.max(...apart) };
    }),
  };
}

/** The part of a tree that crosses one row, as a picture that fills its
 *  cell: `from`..`from + 1` of the tree's rows; or, with `between`, only
 *  what passes from the row above `from` to the row at `from`. */
export function branches(lines, from, between = false) {
  const drawn = [];
  for (const [x1, y1, x2, y2, k] of lines) {
    if (x1 !== x2) {
      // A level line belongs to the row it lies in; one between two
      // rows, to the lower.
      if (!between && y1 >= from && y1 < from + 1) drawn.push([x1, y1 - from, x2, y1 - from, k]);
      continue;
    }
    const [low, high] = [Math.min(y1, y2), Math.max(y1, y2)];
    if (between) {
      if (low < from && high > from) drawn.push([x1, 0, x1, 1, k]);
    } else if (high > from && low < from + 1) drawn.push([x1, Math.max(low, from) - from, x1, Math.min(high, from + 1) - from, k]);
  }
  const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
  svg.setAttribute('viewBox', '0 0 1 1');
  svg.setAttribute('preserveAspectRatio', 'none');
  svg.setAttribute('aria-hidden', 'true');
  // Every line twice: as it is seen, and wider and unseen, for a pointer
  // to find it. Both name their join.
  for (const hit of [false, true]) {
    for (const [x1, y1, x2, y2, k] of drawn) {
      const line = document.createElementNS('http://www.w3.org/2000/svg', 'line');
      for (const [name, value] of [['x1', x1], ['y1', y1], ['x2', x2], ['y2', y2], ['data-join', k]]) line.setAttribute(name, value);
      if (hit) line.setAttribute('class', 'hit');
      svg.append(line);
    }
  }
  return el('td', { class: 'pos-tree' }, svg);
}

/** Two groups of alleles far apart, if the alleles fall into such: the
 *  sizes of the groups and the smallest number of positions between an
 *  allele of one and an allele of the other. Each group holds at least
 *  three alleles, and the step between the groups is at least three
 *  positions and at least twice any step inside a group. */
export function twoGroups(matrix) {
  const n = matrix.length;
  if (n < 6) return null;
  const joins = join(matrix, nearest(matrix));
  const last = joins[joins.length - 1];
  const inside = Math.max(0, ...joins.slice(0, -1).map((j) => j.height));
  const size = (id) => (id < n ? 1 : size(joins[id - n].left) + size(joins[id - n].right));
  const sizes = [size(last.left), size(last.right)];
  return Math.min(...sizes) >= 3 && last.height >= 3 && last.height >= 2 * inside ? { sizes, apart: last.height } : null;
}
