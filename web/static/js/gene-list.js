// The gene list: where it comes from (built in, found by sequence, or the
// user's own), the genome picture of it, and the list itself, shown and
// edited.

import { $, download, el, hint, plural } from './dom.js?v=BUILD';
import { genomePicture } from './genome.js?v=BUILD';
import { applyFound, findGenes, renderFound, searching, waiting } from './locate.js?v=BUILD';
import { askCheck, geneListText, geneRows, keepNames, names, parseGeneList } from './names.js?v=BUILD';
import { sortGenes } from './words.js?v=BUILD';

/** The locus on display in the picture, kept between drawings. */
const view = { focus: null };

const buildName = () => ($('opt-build').value === '37' ? 'GRCh37' : 'GRCh38');

/** Use the gene list of `source`: the built-in one, a search, or the user's
 *  own (which starts as a copy of the list in use). */
function useSource(source) {
  if (source === 'builtin') {
    Object.assign(names, { rows: null, source: 'builtin', origin: {} });
  } else if (source === 'own' && names.source !== 'own') {
    Object.assign(names, { rows: geneRows().map((r) => ({ ...r })), source: 'own', origin: {} });
  } else if (source === 'search') {
    if (!names.found) {
      findGenes(renderGeneList);
      return;
    }
    names.source = 'search';
    applyFound();
    renderGeneList();
    return;
  }
  keepNames();
  renderGeneList();
  askCheck();
}

const genesIn = (rows) => new Set(rows.filter((r) => r.build === buildName()).map((r) => r.gene)).size;

/** A gene list as a file to keep: a comment line saying what it is, then
 *  the rows. `#` lines are skipped when a list is loaded. */
function saveList(name, what, text) {
  download(name, `# igpop gene list: ${what}; saved ${new Date().toISOString().slice(0, 10)}\n${text.replace(/\n?$/, '\n')}`);
}

const fileStem = () => (names.pending ? names.pending.name.replace(/\.[^.]+$/, '') : 'igpop');

/** The list a search gave, as a file: the genes with a place, then the
 *  genes still without one as comment lines, one per place that fits,
 *  ready to be uncommented. The same form the command line writes. */
function foundListText() {
  const lines = [geneListText(geneRows())];
  for (const f of names.found.found.filter((x) => x.outcome !== 'placed' && !names.chosen[x.gene])) {
    lines.push(`# ${f.gene} (${f.outcome}): ${f.why}`);
    for (const p of f.places) lines.push(`#${f.gene}\t${names.found.build}\t${p.contig}\t${p.start}\t${p.end}\t${p.strand}\t# ${p.differences} differences${p.known ? `, GENCODE ${p.known}` : ''}`);
  }
  return lines.join('\n');
}

/** The three sources of a gene list as one switch, and the panel of the
 *  chosen one: what it holds and what can be done with it. */
function renderSources() {
  const choices = [['builtin', 'Built-in list'], ['search', 'Find by sequence'], ['own', 'Your own list']];
  const switcher = el('div', { class: 'source-switch', role: 'radiogroup', 'aria-label': 'Where the positions of the genes come from' },
    choices.map(([value, title]) => el('label', { class: `source-choice${names.source === value ? ' on' : ''}` },
      el('input', { type: 'radio', name: 'gene-source', value, checked: names.source === value, onchange: () => useSource(value) }),
      el('span', { text: title }))));
  const rows = geneRows();
  const save = (label, action) => el('button', { type: 'button', class: 'ghost', text: label, onclick: action });
  let about;
  let actions;
  if (names.source === 'builtin') {
    about = [el('b', { text: names.builtin.label || 'human IGH (curated)' }), `: ${plural(genesIn(rows), 'gene')} on ${buildName()}, chosen by the names of your genes.`];
    const pick = el('select', { 'aria-label': 'A built-in list to save' },
      Object.keys(names.tables ? names.tables.presets : {}).map((locus) => el('option', { value: locus, text: locus })));
    actions = [
      save('Save this list', () => saveList(`${fileStem()}_builtin_genes.tsv`, `built-in, ${names.builtin.label}`, geneListText(rows))),
      names.tables ? el('span', { class: 'source-more' }, 'or the list of ', pick, ' ',
        save('Save', () => saveList(`igpop_${pick.value.replace('/', '_')}_genes.tsv`, `built-in, ${pick.value}, both builds`, names.tables.presets[pick.value]))) : null,
    ];
  } else if (names.source === 'search') {
    const found = names.found && names.found.found;
    about = searching.busy ? 'Finding your genes…'
      : found ? [`${plural(genesIn(rows), 'gene')} with a place`, waiting() ? `, ${waiting()} still to choose.` : '.', ' Save the list to use it again: load it under "Your own list", here or with --coords.']
        : 'Each gene is looked for in the locus its name points to; where its place is not clear, you choose.';
    actions = [
      el('button', { type: 'button', class: found ? 'ghost' : 'primary', disabled: searching.busy || !names.pending, text: found ? 'Search again' : 'Find the genes', onclick: () => findGenes(renderGeneList) }),
      found ? save('Save the found list', () => saveList(`${fileStem()}_found_genes.tsv`, `found by sequence for ${names.pending ? names.pending.name : 'a file'}`, foundListText())) : null,
      hint('How genes are found', el('span', { class: 'help-text' },
        el('span', { text: 'The alleles of each gene are compared with the receptor locus that the gene name points to (IGH, IGK, IGL, TRA/TRD, TRB or TRG), on both strands, and the gene goes where they fit with the fewest differences.' }),
        el('span', { text: 'Where two or more places fit about equally well (a duplicated gene), where the gene is so short that a match is expected by chance (many D genes), or where nothing fits closely, igpop does not guess: it lists the places and you choose.' }),
        el('span', { text: 'The loci are downloaded once, a few megabytes, and searched in this browser. The saved list holds the genes with a place, and the others as comment lines with their places.' }))),
    ];
  } else {
    about = [`${plural(genesIn(rows), 'gene')} on ${buildName()}. Load a file, or change the list at the bottom of this page.`];
    actions = [
      save('Load a list', () => $('gene-file').click()),
      save('Save this list', () => saveList(`${fileStem()}_genes.tsv`, 'your own', geneListText(rows))),
    ];
  }
  return [switcher, el('div', { class: 'source-panel' }, el('p', { class: 'source-about' }, about), el('div', { class: 'source-actions' }, actions))];
}

export function renderGeneList() {
  const rows = geneRows();
  $('gene-source').replaceChildren(...renderSources());
  $('gene-found').replaceChildren(renderFound() || '');
  $('gene-picture').replaceChildren(genomePicture(buildName(), view, renderGeneList) || '');
  const open = names.source === 'search' ? waiting() : 0;
  $('tab-check-genes').textContent = open ? `Gene list (${open} to choose)` : 'Gene list';
  const genes = `${plural(genesIn(rows), 'gene')} on ${buildName()}`;
  $('gene-editor-state').textContent = names.source === 'search' ? `found by sequence, ${genes}` : names.rows ? `your own, ${genes}` : `built-in, ${genes}`;
  $('gene-reset').hidden = !names.rows;
  const wanted = $('gene-filter').value.trim().toLowerCase();
  const shown = rows.map((row, i) => ({ row, i })).filter(({ row }) => !wanted || row.gene.toLowerCase().includes(wanted))
    .sort((a, b) => sortGenes(a.row.gene, b.row.gene) || a.row.build.localeCompare(b.row.build));
  $('gene-table').replaceChildren(
    el('thead', {}, el('tr', {}, ...['Gene', 'Build', 'Contig', 'First base', 'Last base', 'Strand', ''].map((h) => el('th', { scope: 'col', text: h })))),
    el('tbody', {}, shown.map(({ row, i }) => el('tr', {},
      el('th', { scope: 'row', text: row.gene }),
      el('td', { text: row.build }), el('td', { text: row.contig }),
      el('td', { class: 'num', text: row.start.toLocaleString('en') }), el('td', { class: 'num', text: row.end.toLocaleString('en') }),
      el('td', { text: row.strand === '.' ? 'either' : row.strand }),
      el('td', {}, el('button', { type: 'button', class: 'link', 'aria-label': `Remove ${row.gene} on ${row.build}`, text: 'remove', onclick: () => setGeneList(rows.filter((_, k) => k !== i)) }))))));
}

/** Use `rows` as the gene list (null = the built-in one) and check again. */
function setGeneList(rows) {
  Object.assign(names, { rows, source: rows ? 'own' : 'builtin', origin: {} });
  keepNames();
  renderGeneList();
  askCheck();
}

export function wireGeneList() {
  $('gene-filter').addEventListener('input', renderGeneList);
  $('gene-reset').addEventListener('click', () => setGeneList(null));
  $('gene-upload').addEventListener('click', () => $('gene-file').click());
  $('opt-build').addEventListener('change', renderGeneList);
  $('gene-file').addEventListener('change', async () => {
    const file = $('gene-file').files[0];
    $('gene-file').value = '';
    if (!file) return;
    try {
      setGeneList(parseGeneList(await file.text()));
      $('check-error').hidden = true;
    } catch (error) {
      $('check-error').textContent = `${file.name}: ${error.message}`;
      $('check-error').hidden = false;
    }
  });
  $('gene-download').addEventListener('click', () => saveList(`${fileStem()}_genes.tsv`, names.source === 'builtin' ? `built-in, ${names.builtin.label}` : names.source === 'search' ? 'found by sequence' : 'your own', geneListText(geneRows())));
  $('gene-add').addEventListener('submit', (event) => {
    event.preventDefault();
    const form = new FormData(event.target);
    const row = { gene: form.get('gene').trim(), build: form.get('build'), contig: form.get('contig').trim(), start: Number(form.get('start')), end: Number(form.get('end')), strand: form.get('strand') };
    const rows = geneRows();
    if (row.end < row.start) {
      $('check-error').textContent = 'The last base of a gene cannot lie before its first base.';
      $('check-error').hidden = false;
      return;
    }
    if (rows.some((r) => r.gene === row.gene && r.build === row.build)) {
      $('check-error').textContent = `${row.gene} is already in the list for ${row.build}. Remove it first to change it.`;
      $('check-error').hidden = false;
      return;
    }
    $('check-error').hidden = true;
    setGeneList([...rows, row]);
    event.target.reset();
  });
}

