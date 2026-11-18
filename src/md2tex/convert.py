"""記事（Markdown）をLaTeXに変換する。"""

from __future__ import annotations

import re
import subprocess
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent

BOX = {
    "axm": "公理", "def": "定義", "thm": "定理", "cor": "系", "lem": "補題",
    "conj": "予想", "prop": "命題", "fml": "公式", "prf": "証明",
    "ex": "例", "exc": "問題", "rem": "注意",
}
COLOR = {
    "def": "green!45!black", "fml": "blue!55!black", "thm": "red!55!black",
    "ex": "orange!60!black", "rem": "gray!70!black",
}
DEFAULT_COLOR = "black!60"
# KaTeXに合わせ、ϕは\phi、φは\varphiとする（ϵ・εも同様）
GREEK = {
    "α": r"\alpha", "β": r"\beta", "γ": r"\gamma", "δ": r"\delta",
    "ϵ": r"\epsilon", "ε": r"\varepsilon", "ζ": r"\zeta", "η": r"\eta",
    "θ": r"\theta", "ι": r"\iota", "κ": r"\kappa", "λ": r"\lambda",
    "μ": r"\mu", "ν": r"\nu", "ξ": r"\xi", "π": r"\pi", "ρ": r"\rho",
    "σ": r"\sigma", "τ": r"\tau", "υ": r"\upsilon", "ϕ": r"\phi",
    "φ": r"\varphi", "χ": r"\chi", "ψ": r"\psi", "ω": r"\omega",
    "Γ": r"\Gamma", "Δ": r"\Delta", "Θ": r"\Theta", "Λ": r"\Lambda",
    "Ξ": r"\Xi", "Π": r"\Pi", "Σ": r"\Sigma", "Φ": r"\Phi", "Ψ": r"\Psi",
    "Ω": r"\Omega",
}
GREEK_RE = re.compile("[" + "".join(GREEK) + "]")

PREAMBLE = r"""\documentclass[a4paper,11pt]{ltjsarticle}
\usepackage[margin=25mm]{geometry}
\usepackage{amsmath,amssymb}
\usepackage{graphicx}
\usepackage[most]{tcolorbox}
\usepackage{booktabs,xltabular}
\usepackage[hidelinks]{hyperref}
\tcbset{breakable,fonttitle=\bfseries\sffamily,boxrule=0.6pt,arc=1.5mm,
  left=3mm,right=3mm,top=2mm,bottom=2mm,before skip=4mm,after skip=4mm}
\setlength{\parindent}{0pt}
\setlength{\parskip}{0.6\baselineskip}
"""


def _tsv(name: str) -> list[list[str]]:
    return [ln.split("\t") for ln in (ROOT / name).read_text(encoding="utf-8").splitlines()]


class References:
    """[[slug]]を初出順の番号に置き換え、末尾の一覧を作る。"""

    def __init__(self) -> None:
        self.refs = tomllib.loads((ROOT / "refs.toml").read_text(encoding="utf-8"))
        self.master = tomllib.loads((ROOT / "refs-master.toml").read_text(encoding="utf-8"))
        self.slug2md = {p[1]: p[0] for p in _tsv("slugs.tsv") if len(p) == 2}
        self.md2title = {p[0]: p[1] for p in _tsv("md.tsv") if len(p) >= 2}
        self.md2url = {
            p[2]: "https://mathlog.info" + p[1]
            for p in _tsv("articles.tsv")
            if len(p) >= 4 and p[1].startswith("/")
        }
        self.cited: list[str] = []

    def cite(self, slug: str) -> str:
        if slug not in self.cited:
            self.cited.append(slug)
        return rf"\textsuperscript{{[{self.cited.index(slug) + 1}]}}"

    def bibliography(self) -> list[str]:
        if not self.cited:
            return []
        res = [
            r"\section*{参考文献}",
            r"\begin{enumerate}\renewcommand{\labelenumi}{[\arabic{enumi}]}",
        ]
        for slug in self.cited:
            r = {**self.master.get(slug, {}), **self.refs.get(slug, {})}
            md = self.slug2md.get(slug, "")
            text = r.get("citation") or r.get("title") or self.md2title.get(md, slug)
            url = r.get("url") or self.md2url.get(md)
            item = escape(re.sub(r",?\s*https?://\S+", "", text))
            if url:
                item += rf"\\ \url{{{url}}}"
            res.append(r"\item " + item)
        res.append(r"\end{enumerate}")
        return res


def math(s: str) -> str:
    s = GREEK_RE.sub(lambda m: GREEK[m[0]] + " ", s)
    return re.sub(
        r"\\tag\{([^}]*)\}",
        lambda m: r"\tag{" + re.sub(r"(?<!\\)_", r"\_", m[1]) + "}",
        s,
    )


def escape(s: str) -> str:
    s = s.replace("\\", r"\textbackslash{}")
    s = re.sub(r"([&%#_{}])", r"\\\1", s)
    return s.replace("~", r"\textasciitilde{}").replace("^", r"\textasciicircum{}")


def inline(s: str, refs: References) -> str:
    """インライン記法（数式・コード・リンク・参照・太字・斜体）を変換する。"""
    res = []
    for i, part in enumerate(re.split(r"(`[^`]+`|\$[^$]+\$)", s)):
        if i % 2:
            if part.startswith("`"):
                res.append(r"\texttt{" + escape(part[1:-1]) + "}")
            else:
                res.append("$" + math(part[1:-1]) + "$")
            continue
        for q in re.split(r"(\*\*|\*|\[[^\]]+\]\([^)\s]+\)|\[\[[^\]]+\]\])", part):
            if not q:
                continue
            if q == "**":
                res.append("\0")
            elif q == "*":
                res.append("\1")
            elif q.startswith("[[") and q.endswith("]]"):
                res.append(refs.cite(q[2:-2]))
            elif m := re.match(r"^\[([^\]]+)\]\(([^)\s]+)\)$", q):
                text = inline(m[1], refs)
                url = m[2]
                if url.startswith(("http://", "https://")):
                    url_esc = url.replace("#", r"\#").replace("%", r"\%")
                    res.append(rf"\href{{{url_esc}}}{{{text}}}")
                else:
                    res.append(text)
            else:
                res.append(escape(q))
    t = "".join(res)
    if t.count("\0") % 2:
        raise ValueError(f"**が対になっていません: {s}")
    t = re.sub("\0(.*?)\0", r"\\textbf{\1}", t)
    t = re.sub("\1([^\1]*?)\1", r"\\textit{\1}", t)
    return t.replace("\1", "*")


def image(src: Path, path: str, out: Path) -> str:
    """SVGはPDFに変換し、等倍（本文幅を超えるときは本文幅）で取り込む。"""
    img = src.parent / path
    if img.suffix != ".svg":
        raise ValueError(f"SVG以外の画像には対応していません: {path}")
    pdf = out / (img.stem + ".pdf")
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf), str(img)], check=True)
    m = re.search(r'<svg[^>]*\bwidth="([\d.]+)"', img.read_text(encoding="utf-8"))
    if not m:
        raise ValueError(f"SVGの幅が読み取れません: {path}")
    w = float(m[1]) * 0.75  # px → bp
    return (
        "\\begin{center}\n"
        rf"\includegraphics[width=\dimexpr\ifdim {w}bp<\linewidth {w}bp\else\linewidth\fi\relax]{{{pdf.name}}}"
        "\n\\end{center}"
    )


_ALIGN_X = {
    "l": r">{\raggedright\arraybackslash}X",
    "c": r">{\centering\arraybackslash}X",
    "r": r">{\raggedleft\arraybackslash}X",
}
_SEP_RE = re.compile(r"\s*\|(?:\s*:?-+:?\s*\|)+\s*$")


def _split_row(line: str) -> list[str]:
    """数式・インラインコード内の|を除いて表の行をセルに分割する。"""
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    cells: list[str] = []
    cur: list[str] = []
    in_math = False
    in_code = False
    idx = 0
    while idx < len(s):
        ch = s[idx]
        if ch == "\\" and idx + 1 < len(s):
            cur.append(s[idx : idx + 2])
            idx += 2
            continue
        if ch == "`" and not in_math:
            in_code = not in_code
        elif ch == "$" and not in_code:
            in_math = not in_math
        elif ch == "|" and not in_math and not in_code:
            cells.append("".join(cur).strip())
            cur = []
            idx += 1
            continue
        cur.append(ch)
        idx += 1
    cells.append("".join(cur).strip())
    return cells


def _cell_width(cell: str) -> int:
    """列幅の目安として表示文字数を概算する。"""
    s = re.sub(r"\[([^\]]+)\]\([^)\s]+\)", r"\1", cell)
    s = re.sub(r"\\[A-Za-z]+", "x", s)
    return len(re.sub(r"[$`*{}\\]", "", s))


def _table(rows: list[list[str]], aligns: list[str], refs: References) -> str:
    """Markdownの表をtabularまたはxltabularに変換する。"""
    ncols = len(aligns)
    widths = [max((_cell_width(r[c]) if c < len(r) else 0) for r in rows) for c in range(ncols)]
    compact = sum(widths) <= 45 and max(widths, default=0) <= 20
    if compact:
        spec = "".join(aligns)
    else:
        has_wide = any(w > 12 for w in widths)
        max_col = widths.index(max(widths))
        spec = "".join(
            _ALIGN_X[a] if (w > 12 or (not has_wide and c == max_col)) else a
            for c, (a, w) in enumerate(zip(aligns, widths))
        )

    def fmt_row(r: list[str]) -> str:
        padded = r + [""] * (ncols - len(r))
        return " & ".join(inline(c, refs) for c in padded[:ncols]) + r" \\"

    header = fmt_row(rows[0])
    body_rows = [fmt_row(r) for r in rows[1:]]
    if compact:
        lines = [
            r"\begin{center}",
            r"{\renewcommand{\arraystretch}{1.25}",
            rf"\begin{{tabular}}{{{spec}}}",
            r"\toprule",
            header,
            r"\midrule",
            *body_rows,
            r"\bottomrule",
            r"\end{tabular}}",
            r"\end{center}",
        ]
    else:
        lines = [
            r"{\renewcommand{\arraystretch}{1.25}",
            rf"\begin{{xltabular}}{{\linewidth}}{{{spec}}}",
            r"\toprule",
            header,
            r"\midrule",
            r"\endhead",
            r"\bottomrule",
            r"\endfoot",
            *body_rows,
            r"\end{xltabular}}",
        ]
    return "\n".join(lines)


def convert(src: Path, out: Path) -> Path:
    """記事srcを変換し、outに書き出したtexのパスを返す。"""
    out.mkdir(parents=True, exist_ok=True)
    refs = References()
    lines = src.read_text(encoding="utf-8").splitlines()
    try:
        doc_title = refs.md2title.get(str(src.relative_to(ROOT)))
    except ValueError:
        doc_title = None
    h_shift = 0
    if doc_title is None:
        first_idx = next((idx for idx, line in enumerate(lines) if line.strip()), None)
        if first_idx is not None and (m := re.match(r"# (.*)", lines[first_idx])):
            doc_title = m[1].strip()
            lines = lines[first_idx + 1 :]
            h_shift = 1
        else:
            doc_title = src.stem
    body: list[str] = []
    counters: dict[str, int] = {}
    lists: list[tuple[int, str]] = []  # 開いているリストの(インデント, 環境名)
    in_box = False

    def close_lists(to: int = 0) -> None:
        while len(lists) > to:
            _, env = lists.pop()
            body.append(rf"\end{{{env}}}")

    def add_list_item(ind: int, env: str, text: str) -> None:
        while lists and (lists[-1][0] > ind or (lists[-1][0] == ind and lists[-1][1] != env)):
            close_lists(len(lists) - 1)
        if not lists or lists[-1][0] < ind:
            lists.append((ind, env))
            body.append(rf"\begin{{{env}}}")
        body.append(r"\item " + inline(text, refs))

    i = 0
    while i < len(lines):
        ln = lines[i]
        i += 1
        if ln.strip() == "$$":
            close_lists()
            buf = []
            while lines[i].strip() != "$$":
                buf.append(math(lines[i]))
                i += 1
            i += 1
            body.append("\\[\n" + "\n".join(buf) + "\n\\]")
        elif m := re.match(r"\s*\$\$(.+)\$\$\s*$", ln):
            close_lists()
            body.append("\\[\n" + math(m[1].strip()) + "\n\\]")
        elif ln.lstrip().startswith("```"):
            close_lists()
            buf = []
            while i < len(lines) and not lines[i].lstrip().startswith("```"):
                buf.append(lines[i])
                i += 1
            i += 1
            body.append("\\begin{verbatim}\n" + "\n".join(buf) + "\n\\end{verbatim}")
        elif ln.startswith("&&&"):
            close_lists()
            if in_box:
                if ln.strip() != "&&&":
                    raise ValueError(f"囲みが閉じていません: {ln}")
                body.append(r"\end{tcolorbox}")
                in_box = False
                continue
            m = re.match(r"&&&(\w*)\s*(.*?)(?:\s*\[([\w-]+)\])?\s*$", ln)
            typ, title = m[1], m[2]
            if typ and typ not in BOX:
                raise ValueError(f"未対応の囲みです: {ln}")
            head = inline(title, refs)
            if typ:
                counters[typ] = counters.get(typ, 0) + 1
                head = f"{BOX[typ]} {counters[typ]}" + (f"（{head}）" if head else "")
            opt = f"colframe={COLOR.get(typ, DEFAULT_COLOR)},colback=white"
            if head:
                opt += f",title={{{head}}}"
            body.append(rf"\begin{{tcolorbox}}[{opt}]")
            in_box = True
        elif m := re.match(r"(#{1,4}) (.*)", ln):
            lvl = len(m[1]) - h_shift
            if not 1 <= lvl <= 3:
                raise ValueError(f"未対応の記法です: {ln}")
            close_lists()
            cmd = ("section", "subsection", "subsubsection")[lvl - 1]
            body.append(rf"\{cmd}{{{inline(m[2], refs)}}}")
        elif m := re.match(r"!\[(.*?)\]\((.*?)\)\s*$", ln):
            close_lists()
            body.append(image(src, m[2].split(" ")[0], out))
        elif ln.lstrip().startswith(">"):
            close_lists()
            qbuf = [re.sub(r"^\s*>\s?", "", ln)]
            while i < len(lines) and lines[i].lstrip().startswith(">"):
                qbuf.append(re.sub(r"^\s*>\s?", "", lines[i]))
                i += 1
            qbody = [inline(q, refs) if q.strip() else "" for q in qbuf]
            body.append("\\begin{quote}\n" + "\n".join(qbody) + "\n\\end{quote}")
        elif ln.lstrip().startswith("|") and i < len(lines) and _SEP_RE.match(lines[i]):
            close_lists()
            header = _split_row(ln)
            sep_cells = _split_row(lines[i])
            i += 1
            aligns = [
                "c" if c.startswith(":") and c.endswith(":")
                else "r" if c.endswith(":")
                else "l"
                for c in sep_cells
            ]
            trows = [header]
            while i < len(lines) and lines[i].lstrip().startswith("|"):
                trows.append(_split_row(lines[i]))
                i += 1
            body.append(_table(trows, aligns, refs))
        elif m := re.match(r"( *)- (.*)", ln):
            add_list_item(len(m[1]), "itemize", m[2])
        elif m := re.match(r"( *)\d+\. (.*)", ln):
            add_list_item(len(m[1]), "enumerate", m[2])
        elif ln.strip() == "":
            close_lists()
            body.append("")
        elif re.match(r"\s*#", ln):
            raise ValueError(f"未対応の記法です: {ln}")
        else:
            close_lists()
            body.append(inline(ln, refs))
    close_lists()
    if in_box:
        raise ValueError("囲みが閉じていません")

    tex = "\n".join(
        [
            PREAMBLE + rf"\title{{{inline(doc_title, refs)}}}",
            r"\date{}",
            r"\begin{document}",
            r"\maketitle",
            *body,
            *refs.bibliography(),
            r"\end{document}",
            "",
        ]
    )
    path = out / (src.stem + ".tex")
    path.write_text(tex, encoding="utf-8")
    return path
