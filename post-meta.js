/*
 * Per-post meta strip — populated from data.js so subtype / technical level /
 * date stay in sync with what the Thought Cloud index shows for the same item.
 *
 * Usage: drop one of
 *     <div class="post-meta-strip below" data-slug="my-slug"></div>
 *     <div class="post-meta-strip above" data-slug="my-slug"></div>
 * into the article header, and include this file plus data.js.
 *
 * The `above` / `below` modifier controls the margin only — the strip
 * contents are identical (subtype · technical-dots word · long date).
 */
(function () {
    'use strict';

    const SUBTYPE_LABELS = {
        essay: 'essay', note: 'note',
        'journal-article': 'journal article', preprint: 'preprint',
    };
    const TYPE_LABELS = {
        essay: 'essay', visual: 'visual', paper: 'paper', software: 'software',
    };
    const TECHNICAL_GLYPHS = { 1: '●○○', 2: '●●○', 3: '●●●' };
    const TECHNICAL_LABELS = {
        1: 'Less technical',
        2: 'Somewhat technical',
        3: 'More technical',
    };
    const MONTHS = [
        'January','February','March','April','May','June',
        'July','August','September','October','November','December',
    ];

    function formatLongDate(iso) {
        if (!iso) return '';
        const parts = iso.split('-');
        if (parts.length < 3) return '';
        const month = MONTHS[parseInt(parts[1], 10) - 1] || '';
        const day = parseInt(parts[2], 10);
        return `${month} ${day}, ${parts[0]}`;
    }

    // Word count formatter — raw under 1000, "X.Yk" with one decimal in
    // thousands once over. Examples: 340 → "340 words", 4720 → "4.7k words",
    // 12500 → "12.5k words". No "min read" — that convention is misleading
    // (reading speed varies 2–3× across readers and material).
    function formatWordCount(n) {
        if (n < 1000) return `${n} words`;
        return `${(n / 1000).toFixed(1)}k words`;
    }

    function countWords(el) {
        if (!el) return 0;
        const text = (el.textContent || '').trim();
        if (!text) return 0;
        return text.split(/\s+/).length;
    }

    function findItemBySlug(slug) {
        if (!window.thoughtCloudData) return null;
        return window.thoughtCloudData.find(it => {
            const href = (it.href || '').replace(/\/$/, '');
            return href === slug;
        }) || null;
    }

    function makeSeparator() {
        const s = document.createElement('span');
        s.className = 'post-meta-sep';
        s.textContent = '·';
        return s;
    }

    function render(strip) {
        const slug = strip.dataset.slug;
        if (!slug) return;
        const it = findItemBySlug(slug);
        if (!it) return;

        // Subtype (falls back to type label)
        const subKey = it.subtype && SUBTYPE_LABELS[it.subtype] ? it.subtype : null;
        const typeLabel = subKey ? SUBTYPE_LABELS[subKey]
                                 : (TYPE_LABELS[it.type] || it.type);
        const type = document.createElement('span');
        type.className = 'post-meta-type';
        type.textContent = typeLabel;
        strip.appendChild(type);

        // Technical: dots + always-visible word (no hover-hide on post pages —
        // there's only one strip on the page, clarity beats compactness).
        if (TECHNICAL_GLYPHS[it.technical]) {
            strip.appendChild(makeSeparator());
            const tech = document.createElement('span');
            tech.className = 'post-meta-technical';
            tech.setAttribute('aria-label', TECHNICAL_LABELS[it.technical]);

            const dots = document.createElement('span');
            dots.className = 'post-meta-dots';
            dots.textContent = TECHNICAL_GLYPHS[it.technical];
            tech.appendChild(dots);

            const word = document.createElement('span');
            word.className = 'post-meta-word';
            word.textContent = TECHNICAL_LABELS[it.technical];
            tech.appendChild(word);

            strip.appendChild(tech);
        }

        // Word count — read from the precomputed wordcounts.js manifest, the
        // SAME source the Thought Cloud index card uses, so the two numbers are
        // guaranteed identical. (A live textContent count here would drift: it
        // double-counts footnote text via the hover-tooltip clones footnotes.js
        // injects, and any whitespace/markup difference vs the build-time pass
        // shows up directly under 1000 words.) Keys are "<slug>/".
        // Fallback: if this slug isn't in the manifest yet (a new post before
        // compute_word_counts.py has run), count .article-body live so the chip
        // still appears — it'll snap to the canonical value on next build.
        const counts = window.thoughtCloudWordCounts || {};
        let wc = counts[slug + '/'] || 0;
        if (!wc) wc = countWords(document.querySelector('.article-body'));
        if (wc > 0) {
            strip.appendChild(makeSeparator());
            const wcSpan = document.createElement('span');
            wcSpan.className = 'post-meta-wordcount';
            wcSpan.textContent = formatWordCount(wc);
            strip.appendChild(wcSpan);
        }

        // The date slot: "Updated <latest date>", opening to what changed,
        // for an item with `updates` in data.js; its publication date otherwise.
        const updates = updatesOf(it);
        if (updates.length) {
            strip.appendChild(makeSeparator());
            strip.appendChild(makeUpdatedToggle(strip, it, updates));
        } else if (it.date) {
            strip.appendChild(makeSeparator());
            const date = document.createElement('span');
            date.className = 'post-meta-date';
            date.textContent = formatLongDate(it.date);
            strip.appendChild(date);
        }
    }

    // An item's updates, newest first: the optional
    // `updates: [{ date, note }]` in data.js.
    function updatesOf(it) {
        return ((it && it.updates) || [])
            .filter(u => u && u.date && u.note)
            .sort((a, b) => (a.date < b.date ? 1 : a.date > b.date ? -1 : 0));
    }

    let updatePanels = 0;

    // The button that stands where the date would, and the panel it opens
    // just under the strip: the notes, then when the piece first came out.
    function makeUpdatedToggle(strip, it, updates) {
        const panel = document.createElement('div');
        panel.className = 'post-updates-body';
        panel.id = `post-updates-${++updatePanels}`;
        panel.hidden = true;
        updates.forEach(u => {
            const entry = document.createElement('div');
            entry.className = 'post-update';
            // One update needs no date of its own: the button has it.
            if (updates.length > 1) {
                const date = document.createElement('div');
                date.className = 'post-update-date';
                date.textContent = formatLongDate(u.date);
                entry.appendChild(date);
            }
            // A blank line starts a new paragraph. A single line break (a
            // hard-wrapped commit message, say) is only a space.
            String(u.note).trim().split(/\n\s*\n/).forEach(text => {
                const para = document.createElement('p');
                para.textContent = text.replace(/\s+/g, ' ').trim();
                if (para.textContent) entry.appendChild(para);
            });
            panel.appendChild(entry);
        });
        if (it.date) {
            const first = document.createElement('div');
            first.className = 'post-update-date post-first-published';
            first.textContent = `First published ${formatLongDate(it.date)}`;
            panel.appendChild(first);
        }
        strip.insertAdjacentElement('afterend', panel);

        const button = document.createElement('button');
        button.type = 'button';
        button.className = 'post-meta-updated';
        button.textContent = `Updated ${formatLongDate(updates[0].date)}`;
        button.setAttribute('aria-expanded', 'false');
        button.setAttribute('aria-controls', panel.id);
        button.addEventListener('click', () => {
            panel.hidden = !panel.hidden;
            button.setAttribute('aria-expanded', String(!panel.hidden));
        });
        return button;
    }

    // Directional header — the .site-header is fixed at top, but hides on
    // scroll-down and reappears on scroll-up. Gives a zen reading experience
    // without losing easy navigation (scroll up briefly to bring nav back).
    // Stays visible near the top regardless of direction (no flicker as the
    // user starts scrolling from the very top).
    function setupDirectionalHeader() {
        const header = document.querySelector('.site-header');
        if (!header) return;

        let lastY = window.scrollY;
        let lastDir = 'up';      // start state: revealed
        let ticking = false;
        const SCROLL_THRESHOLD = 4;          // ignore jitter below this
        const TOP_GRACE_PX = 80;             // always show within this of top

        function update() {
            ticking = false;
            const y = window.scrollY;
            const delta = y - lastY;

            if (y < TOP_GRACE_PX) {
                header.classList.remove('hidden');
            } else if (delta > SCROLL_THRESHOLD && lastDir !== 'down') {
                header.classList.add('hidden');
                lastDir = 'down';
            } else if (delta < -SCROLL_THRESHOLD && lastDir !== 'up') {
                header.classList.remove('hidden');
                lastDir = 'up';
            }
            lastY = y;
        }

        window.addEventListener('scroll', () => {
            if (ticking) return;
            ticking = true;
            window.requestAnimationFrame(update);
        }, { passive: true });
    }

    // Slug a string for use as an HTML element id (and URL fragment).
    // Lowercase, ASCII letters/digits/hyphens only, no leading/trailing
    // hyphens, no double-hyphens.
    function slugify(text) {
        return (text || '')
            .toLowerCase()
            .trim()
            // Strip footnote-number superscripts that creep in via h.textContent
            .replace(/[^\w\s-]/g, '')   // drop punctuation
            .replace(/\s+/g, '-')        // spaces → hyphens
            .replace(/-+/g, '-')         // collapse runs
            .replace(/^-|-$/g, '');      // trim
    }

    // Section navigation (left-side dots). Auto-discovers h2–h5 inside
    // .article-body, assigns each a slugified id (so /post/#section works),
    // and builds a fixed nav column. The first entry is the article title
    // itself (clicks scroll to top). As the reader scrolls, dots fill in
    // up to the current section; the current dot is accented. Hovering the
    // nav reveals the section titles, indented by heading-level depth.
    function setupSectionNav() {
        const body = document.querySelector('.article-body');
        if (!body) return;

        const headings = Array.from(body.querySelectorAll('h2, h3, h4, h5'));
        if (headings.length < 1) return;  // show with ≥1 heading (title + sections)

        // Auto-assign ids (preserve any that already exist). Disambiguate
        // duplicates with -2, -3, … suffixes so each id is unique.
        const usedIds = new Set(
            Array.from(document.querySelectorAll('[id]')).map(el => el.id)
        );
        headings.forEach(h => {
            if (h.id) { usedIds.add(h.id); return; }
            let base = slugify(h.textContent);
            if (!base) return;
            let id = base, n = 2;
            while (usedIds.has(id)) { id = `${base}-${n++}`; }
            h.id = id;
            usedIds.add(id);
        });

        // Determine the shallowest heading level present so we can encode
        // relative depth as data-level. The title is data-level 0 (always
        // top); the shallowest heading becomes level 1; deeper headings
        // get 2, 3 …
        const minLevel = Math.min(...headings.map(h => parseInt(h.tagName[1], 10)));

        const nav = document.createElement('nav');
        nav.className = 'section-nav';
        nav.setAttribute('aria-label', 'Sections');

        const panel = document.createElement('span');
        panel.className = 'section-nav-panel';
        panel.setAttribute('aria-hidden', 'true');
        nav.appendChild(panel);

        // After-click cleanup: blur the just-clicked link so :focus-within
        // releases on the next mouseleave — otherwise the labels stay
        // visible until the user clicks somewhere else on the page.
        function blurOnNextFrame(el) {
            requestAnimationFrame(() => el.blur && el.blur());
        }

        const headerOffsetPx = () =>
            (document.querySelector('.site-header')?.offsetHeight || 0) + 16;

        // ----- Title item (always first) -----
        const titleText = (document.querySelector('.article-title')?.textContent || '').trim();
        const items = [];
        if (titleText) {
            const a = document.createElement('a');
            a.className = 'section-nav-item';
            a.dataset.level = '0';
            a.href = '#';
            const dot = document.createElement('span');
            dot.className = 'section-nav-dot';
            a.appendChild(dot);
            const label = document.createElement('span');
            label.className = 'section-nav-label';
            label.textContent = titleText;
            label.title = titleText;  // full text on hover if the label clips
            a.appendChild(label);
            a.addEventListener('click', (e) => {
                e.preventDefault();
                window.scrollTo({ top: 0, behavior: 'smooth' });
                history.pushState(null, '', location.pathname + location.search);
                blurOnNextFrame(a);
            });
            nav.appendChild(a);
            items.push({ heading: null, link: a, isTitle: true });
        }

        // ----- Section items -----
        headings.forEach(h => {
            const level = parseInt(h.tagName[1], 10) - minLevel + 1;  // +1 for title
            const a = document.createElement('a');
            a.className = 'section-nav-item';
            a.dataset.level = String(level);
            a.href = '#' + h.id;
            const dot = document.createElement('span');
            dot.className = 'section-nav-dot';
            a.appendChild(dot);
            const label = document.createElement('span');
            label.className = 'section-nav-label';
            label.textContent = h.textContent.trim();
            label.title = h.textContent.trim();  // full text on hover if the label clips
            a.appendChild(label);
            a.addEventListener('click', (e) => {
                e.preventDefault();
                const target = document.getElementById(h.id);
                if (!target) return;
                const y = target.getBoundingClientRect().top + window.scrollY
                        - headerOffsetPx();
                window.scrollTo({ top: y, behavior: 'smooth' });
                history.pushState(null, '', '#' + h.id);
                blurOnNextFrame(a);
            });
            nav.appendChild(a);
            items.push({ heading: h, link: a });
        });

        document.body.appendChild(nav);

        // Scroll tracking: title item is active when no heading has been
        // passed yet (intro / above the first heading). Otherwise the
        // most-recent passed heading is active.
        let ticking = false;
        function update() {
            ticking = false;
            const activationY = window.scrollY + headerOffsetPx() + 24;
            let activeIdx = items[0] && items[0].isTitle ? 0 : -1;
            for (let i = 0; i < items.length; i++) {
                const h = items[i].heading;
                if (!h) continue;  // skip the title pseudo-item
                const top = h.getBoundingClientRect().top + window.scrollY;
                if (top <= activationY) activeIdx = i;
                else break;
            }
            for (let i = 0; i < items.length; i++) {
                items[i].link.classList.toggle('passed', i <= activeIdx);
                items[i].link.classList.toggle('active', i === activeIdx);
            }
        }
        const onScrollResize = () => {
            if (ticking) return;
            ticking = true;
            window.requestAnimationFrame(update);
        };
        window.addEventListener('scroll', onScrollResize, { passive: true });
        window.addEventListener('resize', onScrollResize, { passive: true });
        update();

        // If the page was loaded with a hash and the target id only exists
        // after we just assigned it, the browser's initial scroll-to-anchor
        // already missed. Scroll into view ourselves.
        if (location.hash && location.hash.length > 1) {
            const target = document.getElementById(location.hash.slice(1));
            if (target) {
                requestAnimationFrame(() => {
                    const y = target.getBoundingClientRect().top + window.scrollY
                            - headerOffsetPx();
                    window.scrollTo({ top: y, behavior: 'instant' in window ? 'instant' : 'auto' });
                });
            }
        }
    }

    // Mobile nav. Posts ship only the desktop .site-nav (no hamburger /
    // .mobile-menu markup — those live on the index/visuals). post.css already
    // hides .site-nav and reveals .hamburger under 768px, so without this the
    // post header has no navigation on narrow screens. Build both from the
    // existing .site-nav, mirroring main.js's approach on the root pages.
    function setupMobileNav() {
        const header = document.querySelector('.site-header');
        const nav = header && header.querySelector('.site-nav');
        if (!header || !nav) return;
        if (header.querySelector('.hamburger')) return;   // already present — don't duplicate

        const btn = document.createElement('button');
        btn.className = 'hamburger';
        btn.setAttribute('aria-label', 'Menu');
        btn.innerHTML = '<span></span><span></span><span></span>';
        header.appendChild(btn);

        const menu = document.createElement('div');
        menu.className = 'mobile-menu';
        const content = document.createElement('div');
        content.className = 'mobile-menu-content';
        let html = '';
        nav.querySelectorAll('.nav-item').forEach(item => {
            const link = item.querySelector('.nav-link');
            if (!link) return;
            // static-breadcrumb (the "Thought Cloud / Title" item) collapses to
            // just its Thought Cloud link, marked active.
            const active = item.classList.contains('static-breadcrumb')
                || link.classList.contains('active');
            html += `<div class="mobile-nav-item"><a href="${link.getAttribute('href')}" `
                  + `class="mobile-nav-link${active ? ' active' : ''}">${link.innerHTML}</a></div>`;
        });
        content.innerHTML = html;
        menu.appendChild(content);
        document.body.appendChild(menu);

        function close() {
            menu.classList.remove('open');
            header.classList.remove('menu-open');
            document.body.style.overflow = '';
        }
        btn.addEventListener('click', () => {
            if (menu.classList.contains('open')) {
                close();
            } else {
                menu.classList.add('open');
                header.classList.add('menu-open');
                document.body.style.overflow = 'hidden';
            }
        });
        menu.addEventListener('click', (e) => { if (e.target.tagName === 'A') close(); });
        document.addEventListener('keydown', (e) => { if (e.key === 'Escape') close(); });
        // If the viewport widens past the mobile breakpoint while the menu is
        // open, the hamburger is CSS-hidden — close it so the overlay and the
        // body scroll-lock can't get stuck.
        window.addEventListener('resize', () => {
            if (window.innerWidth > 768 && menu.classList.contains('open')) close();
        }, { passive: true });
    }

    function init() {
        document.querySelectorAll('.post-meta-strip').forEach(render);
        setupDirectionalHeader();
        setupSectionNav();
        setupMobileNav();
    }

    if (document.readyState === 'loading') {
        document.addEventListener('DOMContentLoaded', init);
    } else {
        init();
    }
})();
