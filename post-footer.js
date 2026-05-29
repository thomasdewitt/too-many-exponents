/*
 * Post footer — injected at the end of blog-shaped posts (anything with an
 * .article-body). Two parts:
 *   1. A Substack subscribe call-to-action.
 *   2. "Nearby in the Thought Cloud" — the 3 nearest artifacts by semantic
 *      similarity, precomputed at build time (scores.js `neighbors`, which
 *      already excludes de-prioritized items and the post itself).
 *
 * Because the neighbor lists are regenerated whenever the embedding script
 * runs, these links stay current as new artifacts are added — no manual
 * "further reading" upkeep.
 *
 * Requires (load order): data.js, scores.js, then this file.
 */
(function () {
    'use strict';

    const SUBSCRIBE_URL = 'https://thomasddewitt.substack.com/subscribe';
    const N_SHOW = 3;

    const SUBTYPE_LABELS = {
        essay: 'essay', note: 'note',
        'journal-article': 'journal article', preprint: 'preprint',
    };
    const TYPE_LABELS = {
        essay: 'essay', visual: 'visual', paper: 'paper', software: 'software',
    };

    function currentSlug() {
        const parts = location.pathname.split('/').filter(Boolean);
        const i = parts.indexOf('thought-cloud');
        if (i === -1) return null;
        let slug = parts[i + 1] || null;
        if (slug === 'index.html') slug = null;
        return slug;
    }

    function itemBySlug(slug) {
        if (!slug || !window.thoughtCloudData) return null;
        return window.thoughtCloudData.find(
            it => (it.href || '').replace(/\/$/, '') === slug
        ) || null;
    }

    function itemByTitle(title) {
        if (!window.thoughtCloudData) return null;
        return window.thoughtCloudData.find(it => it.title === title) || null;
    }

    function typeLabel(it) {
        const subKey = it.subtype && SUBTYPE_LABELS[it.subtype] ? it.subtype : null;
        return subKey ? SUBTYPE_LABELS[subKey] : (TYPE_LABELS[it.type] || it.type);
    }

    function buildSubscribe() {
        const box = document.createElement('div');
        box.className = 'post-subscribe';
        const line = document.createElement('p');
        line.className = 'post-subscribe-line';
        line.textContent = 'Subscribe on Substack to be notified of new writing.';
        const btn = document.createElement('a');
        btn.className = 'post-subscribe-btn';
        btn.href = SUBSCRIBE_URL;
        btn.target = '_blank';
        btn.rel = 'noopener';
        btn.textContent = 'Subscribe on Substack';
        box.appendChild(line);
        box.appendChild(btn);
        return box;
    }

    function buildNeighborLink(it) {
        const li = document.createElement('li');
        const a = document.createElement('a');
        a.className = 'pn-item';
        a.href = it.external ? it.href : ('../' + (it.href || '').replace(/^\.?\//, ''));
        if (it.external) { a.target = '_blank'; a.rel = 'noopener'; }

        const title = document.createElement('span');
        title.className = 'pn-title';
        title.textContent = it.title;
        if (it.external) {
            const ext = document.createElement('span');
            ext.className = 'pn-ext';
            ext.textContent = ' ↗';
            title.appendChild(ext);
        }
        a.appendChild(title);

        const type = document.createElement('span');
        type.className = 'pn-type';
        type.textContent = typeLabel(it);
        a.appendChild(type);

        if (it.summary) {
            const sum = document.createElement('span');
            sum.className = 'pn-summary';
            sum.textContent = it.summary;
            a.appendChild(sum);
        }
        li.appendChild(a);
        return li;
    }

    function buildNearest(neighbors) {
        const picks = [];
        for (const title of neighbors) {
            const it = itemByTitle(title);
            if (it) picks.push(it);
            if (picks.length >= N_SHOW) break;
        }
        if (!picks.length) return null;

        const nav = document.createElement('nav');
        nav.className = 'post-nearest';
        nav.setAttribute('aria-label', 'Nearby in the Thought Cloud');
        const head = document.createElement('h2');
        head.className = 'post-nearest-head';
        head.textContent = 'Nearby in the Thought Cloud';
        nav.appendChild(head);
        const ul = document.createElement('ul');
        ul.className = 'post-nearest-list';
        picks.forEach(it => ul.appendChild(buildNeighborLink(it)));
        nav.appendChild(ul);
        return nav;
    }

    function build() {
        const body = document.querySelector('.article-body');
        if (!body) return;                          // not a blog-shaped post

        const footer = document.createElement('footer');
        footer.className = 'post-footer';
        footer.appendChild(buildSubscribe());

        const it = itemBySlug(currentSlug());
        const scores = window.thoughtCloudScores;
        const neighbors = it && scores && scores.neighbors
            ? scores.neighbors[it.title] : null;
        if (neighbors && neighbors.length) {
            const nearest = buildNearest(neighbors);
            if (nearest) footer.appendChild(nearest);
        }

        body.insertAdjacentElement('afterend', footer);
    }

    if (document.readyState === 'loading') {
        document.addEventListener('DOMContentLoaded', build);
    } else {
        build();
    }
})();
