"""SVG 그림을 PNG로 바꿔 눈으로 확인할 수 있게 합니다.

준비: LibreOffice(soffice)가 설치되어 있어야 합니다.
사용: python3 운영안내/도구/그림확인.py 그림/01장 /tmp/그림확인
"""
import glob
import os
import re
import subprocess
import sys
import tempfile

# 한글이 들어 있는 글꼴. 없으면 `fc-list :lang=ko`로 찾아 바꿉니다.
FONT = os.environ.get("SVG_FONT", "WenQuanYi Zen Hei")

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
with tempfile.TemporaryDirectory() as tmp:
    copies = []
    for path in sorted(glob.glob(os.path.join(src, "*.svg"))):
        with open(path, encoding="utf-8") as f:
            svg = f.read()
        svg = re.sub(r"""font-family=('[^']*'|\"[^\"]*\")""", f'font-family="{FONT}"', svg)
        copies.append(os.path.join(tmp, os.path.basename(path)))
        with open(copies[-1], "w", encoding="utf-8") as f:
            f.write(svg)
    if not copies:
        sys.exit(f"{src}: SVG 그림이 없습니다")
    subprocess.run(
        ["soffice", "--headless", "--convert-to", "png", "--outdir", out, *copies],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
for path in sorted(glob.glob(os.path.join(out, "*.png"))):
    print(path)
