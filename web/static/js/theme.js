// The colours of the page: light, dark, or as the computer is set. Loaded
// as a plain script in the head, before anything is drawn, so that the page
// never flashes in the other colours. The switch in the header (wired in
// main.js) asks for a change with the event 'igpop-theme'.

(() => {
  const KEY = 'igpop-theme';
  const dark = window.matchMedia('(prefers-color-scheme: dark)');
  const root = document.documentElement;
  const stored = () => {
    try { return localStorage.getItem(KEY) || 'auto'; } catch { return 'auto'; }
  };
  const apply = (choice) => {
    root.dataset.themeChoice = choice;
    root.dataset.theme = choice === 'auto' ? (dark.matches ? 'dark' : 'light') : choice;
  };
  apply(stored());
  dark.addEventListener('change', () => apply(root.dataset.themeChoice));
  document.addEventListener('igpop-theme', (event) => {
    try { localStorage.setItem(KEY, event.detail); } catch { /* the choice lasts for this visit only */ }
    apply(event.detail);
  });
})();
