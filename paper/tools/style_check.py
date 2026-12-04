"""Check the manuscript prose for wording and punctuation that Wikipedia's "Signs of AI writing" page
(https://en.wikipedia.org/wiki/Wikipedia:Signs_of_AI_writing) lists as typical of machine-generated text.

The page says that no single sign proves anything and that the real test is accuracy and sourcing.
This script only finds the surface patterns so a person can look at each one.

Usage (from paper/):  python tools/style_check.py main.tex
Exit code 1 if any flagged pattern is found.
"""
import re
import statistics
import sys
from pathlib import Path

# Words and phrases listed on the page (vocabulary sections for 2023 to 2026, copulative avoidance,
# superficial -ing analyses, promotional language, didactic and hedging disclaimers, section summaries).
WORDS = [
    "additionally", "align with", "aligns with", "boast", "bolster", "crucial", "deep dive", "delve",
    "emphasizing", "emphasising", "enduring", "enhance", "foster", "garner", "highlight", "interplay",
    "intricate", "intricacies", "landscape", "meticulous", "pivotal", "robust", "showcas", "tapestry",
    "testament", "underscor", "valuable", "vibrant", "challenge", "clearer", "dependable", "echoed",
    "leverage", "matters", "multifaceted", "practical", "prioriti", "quietly", "steady", "universally",
    "serves as", "stands as", "functions as", "plays a", "a key", "key role", "notably", "moreover",
    "furthermore", "in summary", "in conclusion", "it is important", "it's important", "worth noting",
    "insight", "comprehensive", "seamless", "nuanced", "groundbreaking", "renowned", "profound",
    "exemplif", "commitment to", "evolving", "focal point", "setting the stage", "shaping the",
    "reflects broader", "in connection with", "connected to", "rather than", "not only", "not just",
    "should be treated", "does not by itself", "not widely", "based on available", "ensuring",
    "highlighting", "reflecting", "symbolizing", "contributing to", "cultivating", "encompassing",
    "realm", "navigate", "journey", "unlock", "harness", "paradigm", "game-changer", "cutting-edge",
    "it's not", "isn't just", "a reminder", "we think", "we believe", "lesson", "utilize", "utilise",
]
PUNCT = {
    "em dash (---)": r"(?<!-)---(?!-)",
    "em dash (unicode)": "\u2014",
    "curly quote (unicode)": "[\u2018\u2019\u201c\u201d]",
    "exclamation mark": r"(?<![\\$])!",
}


def prose(tex: str) -> str:
    """Body text without comments, tables, equations, references and most LaTeX commands."""
    tex = re.sub(r"(?m)(?<!\\)%.*$", "", tex)
    tex = tex.split(r"\begin{document}", 1)[-1]
    tex = tex.split(r"\section*{Abstract}", 1)[-1]                      # skip the title block
    tex = re.sub(r"\\(sub)*section\*?\{[^}]*\}", "\n\n", tex)            # drop headings
    tex = re.sub(r"\\textbf\{(Purpose|Methods|Results|Conclusions|Keywords)\}", " ", tex)
    tex = re.sub(r"\\begin\{(table|tabular|tabularx|figure)\}.*?\\end\{\1\}", " ", tex, flags=re.S)
    tex = re.sub(r"\\\[.*?\\\]", " ", tex, flags=re.S)
    tex = re.sub(r"\\(cite|ref|label|url|href|input|includegraphics|texttt)\{[^}]*\}(\{[^}]*\})?", " ", tex)
    tex = re.sub(r"\\[a-zA-Z]+\*?", " ", tex)
    tex = re.sub(r"[{}~]", " ", tex)
    return re.sub(r"[ \t]+", " ", tex)


def main(path: str) -> int:
    raw = Path(path).read_text()
    text = prose(raw)
    low = text.lower()
    hits = []
    for w in WORDS:
        for m in re.finditer(r"\b" + re.escape(w), low):
            ctx = text[max(0, m.start() - 50): m.end() + 50].replace("\n", " ")
            hits.append((w, ctx))
    body = re.sub(r"(?m)(?<!\\)%.*$", "", raw)
    for name, pat in PUNCT.items():
        for m in re.finditer(pat, body):
            hits.append((name, body[max(0, m.start() - 40): m.end() + 40].replace("\n", " ")))

    sentences = [s for s in re.split(r"(?<=[.?])\s+(?=[A-Z])", re.sub(r"\s+", " ", text)) if len(s.split()) > 3]
    lengths = [len(s.split()) for s in sentences]
    semis = text.count(";")
    colons = len(re.findall(r":(?!\d)", text))
    print(f"{path}: {len(sentences)} sentences, mean {statistics.mean(lengths):.1f} words "
          f"(SD {statistics.pstdev(lengths):.1f}, range {min(lengths)}-{max(lengths)}); "
          f"{sum(8 <= n <= 20 for n in lengths) / len(lengths):.0%} of sentences have 8-20 words; "
          f"{semis} semicolons, {colons} colons in prose")
    for w, ctx in hits:
        print(f"  FLAG [{w}]: ...{ctx.strip()}...")
    print(f"  {len(hits)} flagged pattern(s)")
    return 1 if hits else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "main.tex"))
