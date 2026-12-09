// Running the analysis on display again, with something changed or as it
// was. The page remembers what the run was asked (`state.job`) and, where
// it has them, the sequences (`state.fasta`). Results opened from files
// have no sequences and cannot be run again.

import { $ } from './dom.js?v=BUILD';
import { post } from './engine.js?v=BUILD';
import { aliasText, geneListText, names } from './names.js?v=BUILD';
import { startProgress } from './progress.js?v=BUILD';
import { show, state } from './state.js?v=BUILD';

/** Remember what a run was asked, without its sequences. */
export function remember(job) {
  state.job = { ...job };
  delete state.job.fasta;
}

/** With the sequences in hand a run can be repeated. */
export const canRunAgain = () => Boolean(state.fasta);

/** What a run of these sequences is asked when the page does not know
 *  what the first one was asked (an analysis kept by an earlier version):
 *  the gene list and the names of this browser, and the options as they
 *  stand. */
const asNow = () => ({
  name: `${state.prefix}.fasta`,
  build: state.build || $('opt-build').value,
  marker: state.marker,
  haplotypes: $('opt-hap').checked,
  gnomad: $('opt-gnomad').checked,
  paralog: true,
  coords: names.rows ? geneListText(names.rows) : undefined,
  aliases: aliasText(),
});

/** Run again with `changes` to what was asked. */
export function runAgain(changes = {}) {
  const job = { ...(state.job || asNow()), ...changes };
  remember(job);
  $('progress-name').textContent = job.name;
  startProgress();
  show('progress');
  post({ ...job, fasta: state.fasta });
}
