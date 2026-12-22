#!/usr/bin/env python3
"""Add a festive Christmas layer to a generated SAURUS index.html."""

from pathlib import Path
import sys

ENABLED = True

CSS = r"""
.xmas-ribbon {
    background: linear-gradient(90deg, #7f1d1d, #166534, #7f1d1d, #166534);
    background-size: 200% 100%;
    animation: xmas-sweep 8s ease-in-out infinite;
    color: white; padding: 11px 32px;
    display: flex; align-items: center; gap: 14px;
    font-size: 0.88em; position: relative; z-index: 99;
    border-bottom: 2px solid #fbbf24;
    box-shadow: 0 2px 12px rgba(0,0,0,0.15);
}
.xmas-ribbon.hidden { display: none; }
.xmas-ribbon-text {
    flex: 1; font-weight: 700; color: #fef3c7;
    transition: opacity 0.35s ease;
}
.xmas-ribbon-close {
    background: transparent; border: none; color: #d1d5db;
    font-size: 1.6em; line-height: 1; cursor: pointer;
    padding: 0 4px; flex-shrink: 0;
}
.xmas-ribbon-close:hover { color: white; }
.xmas-decor {
    position: absolute; inset: 0; overflow: hidden;
    pointer-events: none; z-index: 0;
}
.xmas-santa {
    position: absolute; top: 18px; left: -140px;
    font-size: 2.2em; white-space: nowrap;
    animation: xmas-sleigh 24s linear infinite;
    filter: drop-shadow(0 4px 8px rgba(0,0,0,0.35));
}
.xmas-santa span {
    display: inline-block;
    animation: xmas-bob 1.4s ease-in-out infinite;
}
.xmas-snow { position: absolute; inset: 0; }
.xmas-flake {
    position: absolute; top: -24px; color: white;
    animation-name: xmas-fall; animation-timing-function: linear;
    animation-iteration-count: infinite;
}
@keyframes xmas-sweep {
    0%, 100% { background-position: 0% 50%; }
    50% { background-position: 100% 50%; }
}
@keyframes xmas-sleigh {
    from { left: -140px; }
    to { left: 100%; }
}
@keyframes xmas-bob {
    0%, 100% { transform: translateY(0) rotate(-2deg); }
    50% { transform: translateY(-7px) rotate(2deg); }
}
@keyframes xmas-fall {
    0% { transform: translate3d(0, -10px, 0); opacity: 0; }
    10% { opacity: 0.8; }
    100% { transform: translate3d(40px, 700px, 0); opacity: 0; }
}
@media (max-width: 700px) {
    .xmas-ribbon { padding: 9px 16px; font-size: 0.8em; }
    .xmas-santa { font-size: 1.7em; }
}
@media (prefers-reduced-motion: reduce) {
    .xmas-ribbon, .xmas-santa span, .xmas-flake { animation: none !important; }
    .xmas-decor { display: none; }
    .xmas-ribbon-text { transition: none; }
}
"""

RIBBON = """
<div class="xmas-ribbon" id="xmas-ribbon">
    <span aria-hidden="true">🎄</span>
    <span class="xmas-ribbon-text" id="xmas-wish">Merry Christmas from SAURUS!</span>
    <button class="xmas-ribbon-close" id="xmas-close" aria-label="Dismiss Christmas banner" title="Dismiss">×</button>
</div>"""

DECOR = """
<div class="xmas-decor" aria-hidden="true">
    <div class="xmas-snow" id="xmas-snow"></div>
    <div class="xmas-santa"><span>🛷🎅</span></div>
</div>"""

SCRIPT = r"""
<script>
(function () {
    const reduced = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
    const ribbon = document.getElementById('xmas-ribbon');
    const close = document.getElementById('xmas-close');
    const wish = document.getElementById('xmas-wish');

    if (ribbon && close) {
        const KEY = 'saurus_xmas_dismissed';
        try {
            if (localStorage.getItem(KEY) === '1') ribbon.classList.add('hidden');
        } catch (e) {}
        close.addEventListener('click', () => {
            ribbon.classList.add('hidden');
            try { localStorage.setItem(KEY, '1'); } catch (e) {}
        });
    }

    const wishes = [
        'Merry Christmas from SAURUS! 🎄',
        'Wishing you a joyful holiday season! ✨',
        'May your holidays be merry and your genomes bright! 🦖',
        'Happy holidays from the ARGUS family! 🎁'
    ];
    if (wish && !reduced) {
        let i = 0;
        setInterval(() => {
            i = (i + 1) % wishes.length;
            wish.style.opacity = '0';
            setTimeout(() => {
                wish.textContent = wishes[i];
                wish.style.opacity = '1';
            }, 350);
        }, 6000);
    }

    const snow = document.getElementById('xmas-snow');
    if (snow && !reduced) {
        for (let i = 0; i < 24; i++) {
            const flake = document.createElement('span');
            flake.className = 'xmas-flake';
            flake.textContent = i % 3 === 0 ? '❄' : '•';
            flake.style.left = (Math.random() * 100) + '%';
            flake.style.fontSize = (8 + Math.random() * 12) + 'px';
            flake.style.animationDuration = (7 + Math.random() * 8) + 's';
            flake.style.animationDelay = (-Math.random() * 12) + 's';
            snow.appendChild(flake);
        }
    }
})();
</script>"""


def main():
    if not ENABLED:
        print("Christmas layer is disabled.")
        return

    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("index.html")
    html = path.read_text(encoding="utf-8")

    if 'id="xmas-ribbon"' in html:
        print("Christmas layer is already present; nothing to do.")
        return

    anchors = ("</style>", "</nav>", '<header class="hero">', "</body>")
    missing = [anchor for anchor in anchors if anchor not in html]
    if missing:
        raise SystemExit(f"Could not find expected index.html anchors: {missing}")

    html = html.replace("</style>", CSS + "\n</style>", 1)
    html = html.replace("</nav>", "</nav>\n" + RIBBON, 1)
    html = html.replace('<header class="hero">', '<header class="hero">\n' + DECOR, 1)
    html = html.replace("</body>", SCRIPT + "\n</body>", 1)
    path.write_text(html, encoding="utf-8")
    print(f"Christmas layer added to {path}")


if __name__ == "__main__":
    main()
