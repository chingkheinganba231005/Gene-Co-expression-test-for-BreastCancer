// Desktop / mobile versions, paths that work under any sub-path (GitHub Pages), offline support.
export type Layout = "desktop" | "mobile";

/** Root of the site (where bundle/ lives), from <meta name="app-root"> in each page. */
export function appRoot(): string {
  const rel = document.querySelector<HTMLMetaElement>('meta[name="app-root"]')?.content ?? "./";
  return new URL(rel, document.baseURI).href;
}

export type Theme = "system" | "light" | "dark";
const THEME_KEY = "genesis.theme";

export function getTheme(): Theme {
  try {
    const t = localStorage.getItem(THEME_KEY);
    if (t === "light" || t === "dark") return t;
  } catch { /* storage blocked: follow the system */ }
  return "system";
}

export function applyTheme(t: Theme, save = true): void {
  const root = document.documentElement;
  if (t === "system") delete root.dataset.theme;
  else root.dataset.theme = t;
  if (save) try { localStorage.setItem(THEME_KEY, t); } catch { /* not remembered, still applied */ }
}

export function setupLayout(layout: Layout): void {
  applyTheme(getTheme(), false);
  const root = document.documentElement;
  root.classList.add(layout);
  if (layout === "mobile") {
    root.classList.add("phone");
    return;
  }
  const mq = window.matchMedia("(max-width: 760px)"); // the desktop app still adapts to a narrow window
  const apply = () => root.classList.toggle("phone", mq.matches);
  apply();
  mq.addEventListener("change", apply);
}

export const PREF_KEY = "modelA.version";

/** Link to the other version; remembers the choice for the site's start page. */
export function switchVersion(to: Layout): void {
  try { localStorage.setItem(PREF_KEY, to); } catch { /* private mode: the link still works */ }
  window.location.href = new URL(`${to}/`, appRoot()).href;
}

export function registerOffline(): void {
  if (!import.meta.env.PROD || !("serviceWorker" in navigator)) return;
  const root = appRoot();
  navigator.serviceWorker.register(new URL("sw.js", root).href, { scope: root }).catch(() => undefined);
}
