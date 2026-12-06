import json, re, sys, pathlib
proj = pathlib.Path(sys.argv[1]); out = pathlib.Path(sys.argv[2])
deck = json.loads((proj/"deck.json").read_text())
css = (proj/"deck.css").read_text()
fonts = "".join(f'<link rel="stylesheet" href="{f["href"]}">' for f in deck["faces"].values())
slides = []
for sid in deck["order"]:
    h = (proj/"slides"/f"{sid}.html").read_text()
    h = re.sub(r"<aside>.*?</aside>", "", h, flags=re.S)
    slides.append(h)
extra = """
@page { size: 1920px 1080px; margin: 0; }
html, body { margin: 0; padding: 0; }
section { width: 1920px; height: 1080px; position: relative; overflow: hidden;
  break-after: page; page-break-after: always; }
.rise { animation: none !important; }
x-shape.flow-arrow { display: block; flex: none; clip-path: polygon(0 30%, 60% 30%, 60% 0, 100% 50%, 60% 100%, 60% 70%, 0 70%); background: var(--soft); }
table { border-collapse: collapse; width: 100%; }
th { text-align: left; font-weight: 600; color: var(--soft); padding: 12px 16px 12px 0; border-bottom: 2px solid var(--line); }
td { padding: 14px 16px 14px 0; border-bottom: 1px solid var(--line); }
section.dark th { color: var(--on-dark-soft); border-color: #2C5A60; }
section.dark td { border-color: #2C5A60; }
* { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
"""
title = deck.get("title", "Deck")
out.write_text(f'<!doctype html><html><head><meta charset="utf-8"><title>{title}</title>{fonts}<style>{css}{extra}</style></head><body>{"".join(slides)}</body></html>')
print(len(slides), "slides")
