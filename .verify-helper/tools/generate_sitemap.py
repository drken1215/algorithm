
#!/usr/bin/env python3

from pathlib import Path
from urllib.parse import quote
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[2]
SITE = ROOT / ".verify-helper/markdown/_site"

BASE_URL = "https://drken1215.github.io/algorithm/"


def main():
    if not SITE.is_dir():
        raise RuntimeError(f"Site directory not found: {SITE}")

    paths = []

    for path in SITE.rglob("*.html"):
        relative = path.relative_to(SITE)

        # Google 確認用など、検索対象外のファイル
        if path.name.startswith("google"):
            continue
        if path.name == "404.html":
            continue

        if relative == Path("index.html"):
            url = BASE_URL
        else:
            url = BASE_URL + quote(
                relative.as_posix(), safe="/-._~"
            )

        paths.append(url)

    paths = sorted(set(paths))

    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">',
    ]

    for url in paths:
        lines.append(f"  <url><loc>{escape(url)}</loc></url>")

    lines.append("</urlset>")

    output = SITE / "sitemap.xml"
    output.write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8",
    )

    print(f"Generated sitemap with {len(paths)} URLs.")


if __name__ == "__main__":
    main()
