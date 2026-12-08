// The final table: which alleles go into it. An allele that passes
// (supported, or identical to the reference) is in, every other is out,
// until the user decides otherwise for it. Only those decisions are
// kept; the rest follows the verdicts, and so the limit.
//
// The tables are named as in the immunediscover web app:
// `alleles.included.tsv` and `alleles.excluded.tsv`.

import { emit, state } from './state.js?v=BUILD';

/** In the final table by its verdict alone. */
export const passes = (allele) => ['supported', 'matches_reference'].includes(allele.verdict);

export const isIncluded = (allele) => state.choice.get(allele.allele_name) ?? passes(allele);

/** Put `alleles` into the final table or take them out. A decision that
 *  agrees with the verdict is no decision and is not kept. */
export function setIncluded(alleles, included) {
  for (const allele of alleles) {
    if (included === passes(allele)) state.choice.delete(allele.allele_name);
    else state.choice.set(allele.allele_name, included);
  }
  emit('choice');
}

/** The alleles whose place in the final table differs from their verdict. */
export const byHand = () => state.alleles.filter((allele) => isIncluded(allele) !== passes(allele));

/** Forget every decision: the final table follows the verdicts again. */
export function followVerdicts() {
  state.choice.clear();
  emit('choice');
}

/** The files of the selection, as { name: text }: the rows of
 *  alleles.tsv in two tables, and the included sequences where the page
 *  has the sequences of the run. */
export function selectionFiles() {
  const included = new Set(state.alleles.filter(isIncluded).map((allele) => allele.allele_name));
  const [header, ...rows] = (state.files['alleles.tsv'] || '').split('\n').filter((line) => line.length);
  const table = (wanted) => `${[header, ...rows.filter((row) => included.has(row.split('\t')[0]) === wanted)].join('\n')}\n`;
  const files = { 'alleles.included.tsv': table(true), 'alleles.excluded.tsv': table(false) };
  if (state.fasta) {
    files['alleles.included.fasta'] = state.fasta.split(/^(?=>)/m).filter((record) => included.has(record.slice(1).split(/\s/)[0])).join('');
  }
  return files;
}
