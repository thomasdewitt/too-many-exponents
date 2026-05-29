# Thought Cloud — style and conventions

Reference for writing new thought-cloud posts in the same visual and
interactive vocabulary as the existing archive. Captures decisions that
have already proven out on `4-2-26 Too many exponents` and the older
posts, so a future Claude session (or future Thomas) doesn't have to
re-derive them.

If something here looks wrong or out of date, the source of truth is
whichever post most recently exercised the pattern — update the doc to
match.

---

## 1. Visual identity — the "Atlas" theme

Parchment + ink + sienna. The visual language of an old hand-drawn
atlas, applied to scientific writing.

- **Parchment** `#f4efe5` — page background. Both inside plot iframes
  and on the article page itself.
- **Ink** `#2b1f15` — primary text, axis lines, fills.
- **Sienna** `#b8431f` — single accent colour. Links, active state on
  toggle buttons, custom cursor, table-of-contents marker. Use it
  sparingly so it stays loud when it appears.
- **Aged-ink** `#6b5840` — secondary text (annotations, captions,
  inactive toggle labels). Slightly cooler than the ink, easier to read
  alongside real ink.
- **Faded mark** `#a8967a` — section labels in monospace caps
  (`SECTION`, `VIEW`, `H`). Never used for body text.

The palette is rendered in CSS variables at the top of `post.css`.
Plot iframes hardcode the same hex strings; if you change the theme,
change them too.

### Cursor

Custom 4-triangle "plus" sienna arrowheads with a black centre.
Crosshair-style on body, pointer-style with a centre square on
interactive elements. Encoded inline as SVG data-URIs in each plot
iframe (search `cursor: url("data:image/svg+xml,...`). Don't replace
with the OS default — the cursor is part of the aesthetic.

---

## 2. Typography

- **Body** — EB Garamond (Google Fonts), 1.05 rem (~17 px). Generous
  leading. The "old book" feel.
- **Monospace** — IBM Plex Mono, used for tiny section labels in caps
  ("VIEW", "H") and for inline code.
- **Math (prose)** — KaTeX, served by the host page. Inline as `$...$`,
  display as `$$...$$`. Math italics happen automatically.
- **Math (plots)** — MathJax 2.7.9 (see §6), so axis titles can be
  proper TeX.

### Heading scale (article-body)
- h2 — 1.55 rem
- h3 — 1.30 rem
- h4 — 1.00 rem

### Plot text scale
Plot labels and ticks should not be **larger** than article body text.
The set that lands at "exactly body text" for the largest element:

| element            | size (px) |
|--------------------|-----------|
| axis title         | 17        |
| base / inherited   | 17        |
| tick labels        | 15        |
| legend             | 14        |
| annotations        | 14        |
| colorbar title     | 17        |
| colorbar ticks     | 15        |

Body text is 1.05 rem ≈ 17 px, so 17 is the cap. Resist the temptation
to go larger inside plots — when they're embedded at the iframe's
intended width, they will already feel correctly sized.

---

## 3. Page layout

- `--content-max-width: 836 px` — single column, generous but not
  sprawling. Bumped from the historical 760 once we had wider plots.
- Iframes are clamped to the column width by
  `.article-body iframe { max-width: 100% }`.
- For each iframe shape we use, the CSS pins `aspect-ratio` explicitly
  so Atlas (the editor) renders them at the right shape — see
  `post.css` for the current set (`800/420`, `800/450`,
  `600/620`). Add one when you introduce a new iframe shape.
- Figures use the `<figure> / <figcaption>` pattern with the caption
  capped at 85 % width, italic, and in aged-ink. Use this for any
  plot/image that deserves a caption.

---

## 4. Colour palette for data (Tropical Contrast Darker)

Single source of truth: `scripts/colors.py` (in the data analysis
repo). Five-stop discrete palette:

| name        | hex       | role                                           |
|-------------|-----------|------------------------------------------------|
| dark green  | `#184727` | power spectrum                                 |
| lime        | `#5BB33E` | Haar fluctuation                               |
| blue        | `#3674B3` | fBm / filled / case `H0.3_C10`                 |
| magenta     | `#B33683` | FIF / unfilled / case `H0.3_alpha1.8_C10.05`   |
| gold        | `#B38C34` | structure function                             |

For continuous colouring (e.g. q-coloured Rényi families) interpolate
through these in this order — that's `palette_cmap` in `colors.py`.

Per-blog overrides are fine, but document them at the top of the post's
script so future posts don't accidentally reuse the same colour for a
different role.

---

## 5. Static plots (matplotlib, in figures/)

Convention captured in `CLAUDE.md`:

- 2×1 subplots, `figsize=(9, 4)`, dpi 400, white background.
- Remove top and right spines. `ticks="in"`. No grid.
- Data: `'o-'` markers, `markersize=4`, `linewidth=1.5`.
- Reference / theory lines: dashed (`'--'`), `linewidth=1`,
  `alpha=0.7`.
- Axis labels 11 pt, ticks 9 pt, titles 11 pt (only if needed; usually
  no title), legends 9 pt, `frameon=False`.
- Save as PNG to `figures/`, `bbox_inches="tight"`.

These plots are for paper figures, not the interactive blog. The two
roles differ — see §6.

---

## 6. Interactive plots (Plotly iframes in posts)

The blog plots are full HTML pages embedded as `<iframe>`s. They share
a common skeleton — copy from any existing
`site/too-many-exponents-assets/plots/*.html` when starting a new one.

### Required dependencies in `<head>`, in this order

```html
<!-- MathJax MUST come before Plotly so plotly.js detects it. -->
<script src="https://cdnjs.cloudflare.com/ajax/libs/mathjax/2.7.9/MathJax.js?config=TeX-AMS-MML_SVG"></script>
<script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>
<link href="https://fonts.googleapis.com/css2?family=EB+Garamond:ital,wght@0,400;0,600;1,400&family=IBM+Plex+Mono:wght@400;500&display=swap" rel="stylesheet">
```

### Atlas chrome (CSS block at top of `<style>`)

Use the chrome from the existing plots verbatim: parchment body,
custom cursor SVGs, `.controls` bar with monospace section labels,
`.h-btn` (or similar) text buttons with sienna underline on `.active`.

### Plotly layout defaults

```js
const axisStyle = {
  showline: true, mirror: false, ticks: "outside",
  zeroline: false, showgrid: false,
  linecolor: "#2b1f15", tickcolor: "#2b1f15",
  tickfont: { size: 15 }, titlefont: { size: 17 },
};

const layout = {
  paper_bgcolor: "#f4efe5", plot_bgcolor: "#f4efe5",
  font: { family: "'EB Garamond', Georgia, serif",
          color: "#2b1f15", size: 17 },
  // ... grid, axes, etc.
};

const config = {
  displaylogo: false, responsive: true,
  displayModeBar: false,        // no plotly toolbar
};
```

### Math in axis titles

Wrap math variables in `$...$`, with text-mode for surrounding prose:

```js
xaxis: { title: "$\\text{Box size }\\varepsilon$" }
yaxis: { title: "$N(\\varepsilon)$" }
```

MathJax renders the whole title as LaTeX. Plain prose passes through
unchanged inside `\text{}`. Don't try to mix Plotly's HTML-ish
`<i>x</i>` markup with MathJax — pick one and stay there.

### Log axes — taming clutter

Plotly's default for log axes shows minor labels at every 2, 3, 4,...,
9, which on narrow ranges produces lines like
"`2 5 10 2 5 100 2 5 1000 2`". Two fixes:

- `dtick: 1` — major-only (1, 10, 100, …). The default cleanup.
- `dtick: "D2"` — major + minor at 2 and 5 (`0.1, 0.2, 0.5, 1`). Use
  on tight one-decade ranges where major-only feels too sparse.

Only apply where the default actually misbehaves — otherwise leave
Plotly to pick ticks.

### Auto-tight x-range

Plotly's auto-range adds ~5 % padding, and dashed reference lines at
arbitrary x can drag the range way out. To get a stable tight range:

```js
function logRange(xs, pad = 0.02) {
  const lx = xs.filter(v => v > 0 && isFinite(v)).map(Math.log10);
  return [Math.min(...lx) - pad, Math.max(...lx) + pad];
}
// ...
xaxis: { type: "log", range: logRange(dataX), ... },
```

And use `xref: "x domain"` for theoretical-line shapes so they span
the visible panel without affecting the range:

```js
shapes: [{
  type: "line", xref: "x domain", yref: "y",
  x0: 0, x1: 1, y0: D, y1: D,
  line: { color: "#6b5840", width: 1, dash: "dash" },
  opacity: 0.85,
}]
```

### Theoretical-exponent / reference labels

- Place the label **close to the dashed reference line** — that's
  what they belong to. Don't park them in a clear corner of the plot.
- Use `y: lineValue` (e.g. `y: D` or `y: Htheory`) plus `yanchor` and
  a small `yshift: ±3` to sit just above or below the line.
- Pick the side (above or below; left, centre, or right) where the
  curves leave the most space *next to the line*. For monotonic
  curves: opposite end from where the data is on the line's side.
  For curves that converge to the line from one side: the other side.
- The label must stay inside the plot's y-range for every button
  state — `y: lineValue` does this naturally; absolute positions
  like `y: 0.85` only work for one H and silently hide on the others.
  Lesson learned the hard way.

### Cache busting fetched data

Plot iframes fetch their data from `.bin + .json` sidecars. Browser +
iframe + hard reload is a known gotcha where the iframe's `fetch()`
calls still come from cache. Always append a per-page-load cache
buster:

```js
const CACHE_BUSTER = `?v=${Date.now()}`;
fetch(base + ".bin" + CACHE_BUSTER);
fetch(base + ".json" + CACHE_BUSTER);
```

This costs one re-fetch per iframe load. Worth it.

### URL parameters for shareable state

Each plot that has button toggles should read its initial state from
the URL, e.g. `?h=0.5`. Pattern:

```js
const _initial = new URLSearchParams(location.search).get("h") || "0.3";
document.querySelectorAll(".h-btn").forEach(b => {
  b.classList.toggle("active", b.dataset.h === _initial);
});
render(_initial);
```

Useful for both sharing specific views in prose and for taking
button-state screenshots in headless Chrome.

### Iframe auto-resize protocol

For interactive widgets that change height (sliders, accordions, etc.):
the child posts its body height to the parent, and the parent resizes
the iframe.

```js
// In the iframe child:
function postHeight() {
  const h = document.body.getBoundingClientRect().height + 2;
  parent.postMessage({ type: "resize", h }, "*");
}
new ResizeObserver(postHeight).observe(document.body);
```

```js
// In the host page (inline <script> after the iframe):
window.addEventListener("message", e => {
  if (e.data?.type === "resize" && e.source === iframe.contentWindow) {
    iframe.style.height = e.data.h + "px";
  }
});
```

**Don't** set `html, body { height: 100% }` on the child — that creates
a feedback loop: body fills iframe → posts current height + buffer →
parent grows iframe → body grows. Use `min-height` if you need a
minimum, or let the content set the height.

The `+2` buffer accounts for sub-pixel rounding. `+4` or larger
re-enters the feedback loop with `height: 100%` styling, so keep it
small.

---

## 7. Reference data → browser pipeline

The blog plots don't read NetCDF. They read a tiny binary + JSON
format:

- `<case>.bin` — every Float32 variable concatenated little-endian.
- `<case>.json` — `{dims, attrs, variables: {name: {offset, length,
  dims, shape}}}`.

Conversion is `scripts/export_nc_to_binary.py`. JS reads it as:

```js
const v = manifest.variables["structure_func_x"];
const arr = new Float32Array(buf, v.offset * 4, v.length);
```

When you regenerate analysis data:

1. Update the source script(s).
2. Strip the now-stale variables from the relevant `.nc` files — keep
   the rest so the `compute_exponents.py` "check_var" mechanism only
   re-runs what changed. (xarray + drop_vars + write to temp + swap.)
3. Re-run `compute_exponents.py --size <N>`.
4. Re-run `export_nc_to_binary.py --src analysis-results/<N> --dst
   site/too-many-exponents-assets/<N>` to push the new `.bin/.json`
   into the site.

The cache buster (§6) means the browser picks up the new files on the
next iframe load with no further intervention.

---

## 8. Tables and reference data inside posts

Long reference tables (parameter combinations, exponent catalogues,
etc.) go inside `<details>` / `<summary>` and are collapsed by
default. CSS rotates the sienna `▸` chevron 90° on open.

For multi-column tables containing KaTeX math:

```css
td .katex { white-space: nowrap; }
```

— otherwise math wraps mid-expression at narrow widths.

---

## 9. Math in prose vs in plots

| context           | engine    | delimiter        |
|-------------------|-----------|------------------|
| article prose     | KaTeX     | `$...$`, `$$...$$` |
| plot axis titles  | MathJax   | `$...$` inside the title string |
| plot legends      | plain text — neither engine renders into Plotly legends reliably; use unicode if needed |
| plot annotations  | MathJax   | wrap math in `$...$` |

KaTeX is faster and pre-rendered server-side; MathJax handles the
plot-internal case where the SVG is dynamically generated.

---

## 10. File / repo layout

For a new post:

```
post.css                      ← shared Atlas stylesheet (repo root;
                                mirror of personal-website/thought-cloud/post.css)
site/
  <date> <slug>.md            ← post source (markdown)
  <date> <slug>.html          ← rendered (committed); links ../post.css
  STYLE_GUIDE.md              ← this file, shared
  <slug>-assets/              ← post-specific assets
    plots/                    ← interactive iframes
    <data_subdir>/            ← .bin/.json sidecars
    ...
```

Scripts that generate the data live in the parent repo's `scripts/`
directory and write into `site/<slug>-assets/...`.

---

## 11. When to break these rules

- Whenever a post calls for it. The conventions exist so we don't
  re-decide font sizes from scratch every time, not to forbid creative
  choices.
- If you do break a rule, leave a comment in the relevant file
  explaining why, so the next post doesn't accidentally adopt the
  exception.
- If a deviation works well, update this doc.
