// Running the analysis on display again with something changed. The page
// remembers what the run was asked (`state.job`) and, where it has them,
// the sequences (`state.fasta`); results opened from files have neither.

import { $ } from './dom.js?v=BUILD';
import { post } from './engine.js?v=BUILD';
import { startProgress } from './progress.js?v=BUILD';
import { show, state } from './state.js?v=BUILD';

/** Remember what a run was asked, without its sequences. */
export function remember(job) {
  state.job = { ...job };
  delete state.job.fasta;
}

export const canRunAgain = () => Boolean(state.job && state.fasta);

/** Run again with `changes` to what was asked. */
export function runAgain(changes) {
  const job = { ...state.job, ...changes };
  remember(job);
  $('progress-name').textContent = job.name;
  startProgress();
  show('progress');
  post({ ...job, fasta: state.fasta });
}
