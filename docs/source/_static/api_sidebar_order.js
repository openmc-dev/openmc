/* Alphabetize generated class links in the HTML sidebar only. */
(() => {
    'use strict';

    function className(item) {
        if (item.tagName !== 'LI') {
            return null;
        }
        const link = Array.from(item.children).find(child => child.tagName === 'A');
        if (!link || link.origin !== window.location.origin || link.hash) {
            return null;
        }
        // Match Sphinx autosummary class pages, not headings, methods or functions.
        const match = /\/pythonapi\/generated\/(openmc(?:\.[A-Za-z_]\w*)*\.([A-Z]\w*))\.html$/.exec(link.pathname);
        return match ? match[2].toLowerCase() : null;
    }

    function sortClassLinks(list) {
        const original = Array.from(list.children).map(item => [item, className(item)])
            .filter(([, name]) => name !== null);
        const ordered = original.slice().sort(([, a], [, b]) => a < b ? -1 : a > b ? 1 : 0);
        if (ordered.every(([item], index) => item === original[index][0])) {
            return;
        }

        const focused = document.activeElement;
        const restoreFocus = focused && original.some(([item]) => item.contains(focused));

        // Reorder only class-link slots; preserve headings, nested lists, and the
        // live nodes carrying the theme's current/expanded state.
        const slots = original.map(([item]) => {
            const slot = document.createComment('API sidebar class');
            item.before(slot);
            return slot;
        });
        slots.forEach((slot, index) => slot.replaceWith(ordered[index][0]));
        if (restoreFocus && focused.isConnected && document.activeElement !== focused) {
            focused.focus({preventScroll: true});
        }
    }

    function alphabetize() {
        document.querySelectorAll('.wy-menu-vertical ul').forEach(sortClassLinks);
    }

    if (document.readyState === 'loading') {
        document.addEventListener('DOMContentLoaded', alphabetize, {once: true});
    } else {
        alphabetize();
    }
})();
