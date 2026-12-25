"""마크다운의 상대 링크, 제목 링크, 깨지는 굵은 글씨, 물결표, 줄표를 검사합니다.

사용(저장소 맨 위에서): python3 운영안내/도구/글확인.py
문제가 없으면 "문제 0건"이 나옵니다. 바깥 링크는 목록만 만들고 열어 보지 않습니다.
"""
import glob
import os
import re


def slug(title):
    title = re.sub(r"[*`]", "", title.strip()).lower()
    return "".join(c for c in title if c.isalnum() or c in " -_").replace(" ", "-")


def read(path):
    with open(path, encoding="utf-8") as f:
        text = f.read()
    return re.sub(r"```.*?```|`[^`\n]*`", "", text, flags=re.S)


problems, outside = [], set()
for path in sorted(glob.glob("**/*.md", recursive=True)):
    text = read(path)
    for target in re.findall(r"\]\(([^)]+)\)", text):
        if target.startswith("http"):
            outside.add(target)
            continue
        name, _, anchor = target.partition("#")
        full = os.path.normpath(os.path.join(os.path.dirname(path), name)) if name else path
        if not os.path.exists(full):
            problems.append(f"{path}: 없는 파일 {target}")
        elif anchor and anchor not in [slug(h) for h in re.findall(r"^#+ (.+)$", read(full), re.M)]:
            problems.append(f"{path}: 없는 제목 {target}")
    for bad in re.findall(r"[^\s\w*]\*\*[가-힣A-Za-z]\S*", text):
        # 여는 별표는 괜찮고, 문장부호 바로 뒤에서 닫히고 글자가 붙으면 깨집니다.
        if bad[0] in ")]}.,!?%\"'”’":
            problems.append(f"{path}: 굵은 글씨가 깨질 수 있음 {bad[:20]}")
    # 한 문단에 물결표가 둘 이상이면 GitHub가 그 사이를 취소선으로 그립니다.
    if re.search(r"(?<!\\)~", re.sub(r"\]\([^)]*\)", "", text)):
        problems.append(f"{path}: 물결표 앞에 역슬래시가 없음")
    if re.search("[—–]", text):
        problems.append(f"{path}: 줄표가 있음")

print("\n".join(problems))
print(f"문제 {len(problems)}건, 바깥 링크 {len(outside)}개")
