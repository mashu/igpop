// The report of a run as a page to read from top to bottom: what came
// out, which alleles to look at, and whether the run can be relied on.
// Everything is taken from the tables of the run; the report of the
// program itself, as text, is at the end.

import { $, download, el, plural, selectTab } from './dom.js?v=BUILD';
import { datasetsOf } from './populations.js?v=BUILD';
import { scoreModel } from './score.js?v=BUILD';
import { emit, isCandidate, state } from './state.js?v=BUILD';
import { given } from './tsv.js?v=BUILD';
import { HAPLOTYPES, PLACEMENTS, VERDICTS, badge, idWords, sortGenes } from './words.js?v=BUILD';

function inline(text) {
  const out = document.createDocumentFragment();
  for (const piece of text.split(/(`[^`]+`|\*\*[^*]+\*\*)/)) {
    if (piece.startsWith('`')) out.append(el('code', { text: piece.slice(1, -1) }));
    else if (piece.startsWith('**')) out.append(el('b', { text: piece.slice(2, -2) }));
    else if (piece) out.append(piece);
  }
  return out;
}

/** The report of the program, written as a page. */
function fullText(text) {
  const view = el('div', { class: 'prose' });
  const lines = text.split('\n');
  for (let i = 0; i < lines.length; i += 1) {
    const line = lines[i];
    const heading = line.match(/^(#{1,3}) (.*)$/);
    if (heading) {
      view.append(el(`h${heading[1].length + 2}`, {}, inline(heading[2])));
    } else if (line.startsWith('|')) {
      const table = [];
      for (; i < lines.length && lines[i].startsWith('|'); i += 1) table.push(lines[i].slice(1, -1).split('|').map((c) => c.trim()));
      i -= 1;
      const [head, , ...body] = table;
      view.append(el('div', { class: 'scroll' }, el('table', {},
        el('thead', {}, el('tr', {}, head.map((c) => el('th', { scope: 'col' }, inline(c))))),
        el('tbody', {}, body.map((row) => el('tr', {}, row.map((c) => el('td', {}, inline(c)))))))));
    } else if (line.startsWith('- ')) {
      const items = [];
      for (; i < lines.length && lines[i].startsWith('- '); i += 1) items.push(lines[i].slice(2));
      i -= 1;
      view.append(el('ul', {}, items.map((item) => el('li', {}, inline(item)))));
    } else if (line.trim()) {
      view.append(el('p', {}, inline(line)));
    }
  }
  return view;
}

const count = (rows, of) => rows.filter(of).length;

/** A bar of parts, each as wide as its count. A part that leads
 *  somewhere is a button. `parts`: [{ cls, n, label, go }]. */
function stacked(parts, label) {
  const some = parts.filter((part) => part.n > 0);
  return el('div', { class: 'stack', role: 'group', 'aria-label': label }, some.map((part) => el(part.go ? 'button' : 'span', {
    type: part.go ? 'button' : null, class: `seg ${part.cls}`, style: `flex:${part.n}`, title: `${part.n} ${part.label}${part.go ? '. Show them in the list.' : ''}`,
    'aria-label': `${part.n} ${part.label}`, onclick: part.go || null, text: String(part.n) })));
}

/** The key to the colours of a bar. */
const legend = (parts) => el('p', { class: 'legend' }, parts.filter((part) => part.n > 0).map((part) => el('span', { class: 'key' }, el('i', { class: `swatch ${part.cls}` }), ` ${part.label}`)));

/** What came out: the verdicts of the candidates and of the trusted
 *  alleles, each as one bar. */
function outcome() {
  const groups = [['Candidates', 'candidate', state.alleles.filter(isCandidate)], ['Trusted alleles', 'trusted', state.alleles.filter((a) => !isCandidate(a))]].filter(([, , rows]) => rows.length);
  const parts = (rows, kind) => Object.keys(VERDICTS).map((verdict) => ({
    cls: `v-${verdict}`, n: count(rows, (a) => a.verdict === verdict), label: VERDICTS[verdict].label.toLowerCase(), go: () => emit('show-verdict', verdict, kind) }));
  const differences = [...state.variants.values()].reduce((sum, rows) => sum + rows.length, 0);
  const kept = [...state.reference.values()].flat();
  const weak = count(kept, (row) => ['inconclusive', 'needs_confirmation'].includes(row.verdict));
  return [
    el('div', { class: 'outcome' }, groups.flatMap(([name, kind, rows]) => [
      el('span', { class: 'outcome-name' }, el('b', { text: name }), el('small', { class: 'muted', text: String(rows.length) })),
      stacked(parts(rows, kind), `Verdicts of the ${name.toLowerCase()}`)])),
    legend(parts(state.alleles, '')),
    differences || kept.length ? el('p', { class: 'muted', text: `Judged: ${differences.toLocaleString('en')} ${differences === 1 ? 'difference' : 'differences'} from the reference${kept.length ? ` and ${kept.length.toLocaleString('en')} reference bases at positions where another allele of the gene differs${weak ? `, ${weak} of which lack support` : ', all of them supported or without data'}` : ''}.` }) : null,
  ];
}

const SHOWN_AT_MOST = 60;

/** The alleles that did not pass, by verdict, each a button that opens it. */
function toLookAt() {
  const groups = ['needs_confirmation', 'inconclusive', 'not_assessed', 'not_placed'].map((verdict) => [verdict, state.alleles.filter((a) => a.verdict === verdict)]).filter(([, rows]) => rows.length);
  if (!groups.length) return [el('p', { text: 'Nothing: every allele is supported or identical to the reference.' })];
  return groups.map(([verdict, rows]) => {
    // Candidates first: they are the ones being judged.
    const ordered = [...rows.filter(isCandidate), ...rows.filter((a) => !isCandidate(a))];
    return el('section', { class: `look v-${verdict}` },
      el('h4', {}, badge(verdict), el('span', { class: 'muted', text: ` ${rows.length}` })),
      el('p', { class: 'muted', text: VERDICTS[verdict].help }),
      el('div', { class: 'look-alleles' },
        ordered.slice(0, SHOWN_AT_MOST).map((a) => el('button', { type: 'button', class: 'allele-chip', title: idWords(a.reason).replace(/variant\(s\)/g, 'differences').replace(/\bvariants\b/g, 'differences'), onclick: () => emit('show-allele', a.allele_name) },
          a.allele_name, isCandidate(a) ? null : el('small', { text: 'trusted' }))),
        ordered.length > SHOWN_AT_MOST ? el('button', { type: 'button', class: 'link', text: `and ${ordered.length - SHOWN_AT_MOST} more: show all`, onclick: () => emit('show-verdict', verdict, '') }) : null));
  });
}

const STATUS = { ok: ['✓', 'as it should be'], look: ['!', 'worth a look'], note: ['i', 'for information'] };

/** One check of the run: a question, its answer in a sentence, and
 *  where to see more. */
function check(status, question, answer, ...more) {
  return el('section', { class: `check check-${status}` },
    el('h4', {}, el('i', { class: 'check-mark', 'aria-hidden': 'true', text: STATUS[status][0] }), question, el('span', { class: 'sr', text: ` (${STATUS[status][1]})` })),
    el('p', {}, answer),
    ...more.filter(Boolean));
}

const toTab = (id, words) => el('button', { type: 'button', class: 'link', text: words, onclick: () => { selectTab(id); $(id).scrollIntoView({ block: 'start', behavior: 'smooth' }); } });

const genesOf = (rows) => [...new Set(rows.map((a) => a.gene))].sort(sortGenes).join(', ');

/** Whether the run can be relied on: one card per question. */
function checks() {
  const alleles = state.alleles;
  const cards = [];

  // Placement.
  const unclean = Object.keys(PLACEMENTS).filter((status) => status !== 'ok').map((status) => [status, alleles.filter((a) => a.locus_status === status)]).filter(([, rows]) => rows.length);
  const clean = count(alleles, (a) => a.locus_status === 'ok');
  cards.push(check(unclean.length ? 'look' : 'ok', 'Was every allele placed on its gene?',
    unclean.length ? `${clean} of ${alleles.length} alleles fit the gene of their name better than any other gene.` : `Yes: all ${alleles.length} alleles fit the gene of their name better than any other gene.`,
    unclean.length ? el('ul', { class: 'check-list' }, unclean.map(([status, rows]) => el('li', {},
      el('b', { text: `${rows.length} ` }), `${PLACEMENTS[status].label.toLowerCase()}. ${PLACEMENTS[status].help} `,
      el('button', { type: 'button', class: 'link', text: 'Show them', onclick: () => emit('show-placement', status) })))) : null));

  // Genes that the main build does not have.
  const elsewhere = alleles.filter((a) => given(a.build) && a.build !== state.build);
  const noData = alleles.filter((a) => a.verdict === 'not_assessed');
  if (elsewhere.length || noData.length) {
    cards.push(check('note', `Are all genes on ${state.build}?`,
      'No, and this is normal: some genes lie on DNA that the reference chromosome does not have.',
      el('ul', { class: 'check-list' },
        elsewhere.length ? el('li', {}, el('b', { text: `${plural(elsewhere.length, 'allele')} ` }), `of ${genesOf(elsewhere)} were judged on ${[...new Set(elsewhere.map((a) => a.build))].join(', ')}, with older and smaller population data.`) : null,
        noData.length ? el('li', {}, el('b', { text: `${plural(noData.length, 'allele')} ` }), `of ${genesOf(noData)} could not be assessed: no population data could be read for their differences.`) : null)));
  }

  // Population data.
  const builds = [...new Set(alleles.map((a) => a.build).filter(given))];
  const sources = builds.flatMap((build) => datasetsOf(build).map((from) => ({ build, from, used: count([...from.groups.values()], (group) => group.used) })));
  if (sources.length) {
    const silent = sources.filter((source) => !source.used);
    const populations = sources.reduce((sum, source) => sum + source.used, 0);
    cards.push(check(silent.length ? 'look' : 'ok', 'Were the population data read?',
      silent.length ? `${sources.length - silent.length} of ${sources.length} datasets gave counts. Without data: ${silent.map((source) => source.from.title).join(', ')}.`
        : `Yes: ${plural(sources.length, 'dataset')} with ${plural(populations, 'population')} in all.`,
      el('p', { class: 'check-chips' }, sources.map((source) => el('span', { class: `chip${source.used ? '' : ' chip-qc'}`, title: `${source.build}: ${plural(source.used, 'population')} used`, text: `${source.from.title}${builds.length > 1 ? ` (${source.build})` : ''}` }))),
      toTab('tab-data', 'What each dataset contributed')));
  }

  // The score.
  const model = scoreModel();
  if (model) {
    cards.push(check(model.own ? 'ok' : 'note', 'Where do the scores come from?',
      model.own ? `From this run: the ${model.counts.trusted} variants of its trusted alleles were compared with all ${model.counts.arbitrary.toLocaleString('en')} single-base changes that are possible in the same genes, weighted to the same share of transitions.`
        : 'From the built-in curve of human IGHV genes: this run has too few variants of trusted alleles to make its own. This is intended for small sets.',
      toTab('tab-method', 'The curve and its points')));
  }

  // The trusted alleles, judged like candidates.
  const trusted = alleles.filter((a) => !isCandidate(a) && Number(a.n_variants) > 0);
  if (trusted.length) {
    const passed = count(trusted, (a) => a.verdict === 'supported');
    cards.push(check('note', 'Do the trusted alleles pass?',
      `${passed} of ${trusted.length} trusted alleles that differ from the reference come out as supported. Most should: if they do not, look at the gene list and at which alleles are named as trusted before reading the candidates.`,
      stacked([{ cls: 'v-supported', n: passed, label: 'supported' }, { cls: 'v-not_placed', n: trusted.length - passed, label: 'not supported' }], 'Trusted alleles that differ from the reference')));
  }

  // The haplotype check.
  const tested = alleles.filter((a) => Number(a.n_variants) > 0 && HAPLOTYPES[a.hap_status] && a.hap_status !== 'not_checked');
  if (tested.length) {
    const parts = Object.keys(HAPLOTYPES).filter((status) => status !== 'not_checked').map((status) => ({ cls: `h-${status}`, n: count(tested, (a) => a.hap_status === status), label: HAPLOTYPES[status].label.toLowerCase() }));
    cards.push(check('note', 'Were whole sequences found on single chromosomes?',
      `${parts[0].n} of ${tested.length} alleles that differ from the reference have their exact sequence on phased chromosomes. The other outcomes say little against an allele: the panel is small and leaves out rare variants.`,
      stacked(parts, 'Outcome of the haplotype check'), legend(parts)));
  }

  // What the run itself said, apart from what the cards above cover.
  const messages = state.run.warnings.filter((w) => !/not placed cleanly/.test(w));
  if (messages.length) {
    cards.push(check('look', 'What the run noted', plural(messages.length, 'message'),
      el('ul', { class: 'check-list' }, messages.map((w) => el('li', { text: w.replace(/`/g, '') })))));
  }
  return cards;
}

export function renderReport() {
  const view = $('view-report');
  view.replaceChildren();
  if (!state.alleles.length) return;
  const text = state.files['report.md'];
  const run = text ? (text.split('\n').find((line) => line.startsWith('igpop ')) || '').split(' | ').map((part) => part.replace(/`/g, '').replace(/^alleles: .*[\\/]/, 'alleles: ')) : [];
  const cards = checks();
  const toLook = cards.filter((card) => card.classList.contains('check-look')).length;
  const step = (title, lead, ...content) => el('li', { class: 'report-step' }, el('h3', { text: title }), lead ? el('p', { class: 'muted', text: lead }) : null, ...content.flat().filter(Boolean));
  view.append(
    run.length ? el('p', { class: 'report-run' }, run.map((part) => el('span', { class: 'tag', text: part }))) : null,
    el('ol', { class: 'report' },
      step('What came out', 'Each bar is a group of alleles; a part of it leads to those alleles in the list.', outcome()),
      step('Alleles to look at', 'The alleles that did not pass, the candidates first. A name opens the allele with its evidence.', toLookAt()),
      step('Can the result be relied on?', toLook ? `${plural(toLook, 'point')} worth a look, marked with "!".` : 'Nothing stands out.', el('div', { class: 'checks' }, cards)),
      text ? step('The report as text', 'The same content as the program writes it, with every table in full.',
        el('p', {}, el('button', { type: 'button', class: 'link', text: 'Download the report', onclick: () => download(`${state.prefix}.report.md`, text) })),
        el('details', { class: 'fold report-text' }, el('summary', { text: 'Read it here' }), fullText(text))) : null));
}
