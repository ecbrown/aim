# Copyright (C) 2026 Eric Brown
"""Verify the shared equation source and its MathML rendering."""

from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
import re
import sys
from xml.etree import ElementTree


STEM = re.compile(
    r"^\[stem\][ \t]*\n\+{4}\n(?P<display>.*?)^\+{4}[ \t]*$"
    r"|latexmath:\[(?P<inline>[^\]\n]+)\]",
    re.MULTILINE | re.DOTALL,
)


def normalized(expression):
    return " ".join(expression.split())


def expressions(docbook):
    return ElementTree.parse(docbook).findall(".//{*}mathphrase")


def verify_docbook(docbook, sources):
    expected = Counter()
    for source in sources:
        for match in STEM.finditer(source.read_text(encoding="utf-8")):
            expected[normalized(match.group("display") or match.group("inline"))] += 1

    actual = Counter(
        normalized("".join(node.itertext()))
        for node in expressions(docbook)
    )
    if expected != actual or not expected:
        for expression in (expected - actual).elements():
            print(f"Missing or changed equation: {expression}", file=sys.stderr)
        for expression in (actual - expected).elements():
            print(f"Unexpected equation: {expression}", file=sys.stderr)
        return 1
    print(f"Verified {sum(expected.values())} TeX expressions in the shared DocBook source.")
    return 0


class MathMLCheck(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rendered = 0
        self.fallbacks = 0

    def handle_starttag(self, tag, attrs):
        if tag == "math":
            self.rendered += 1
        elif tag == "span" and "math" in (dict(attrs).get("class") or "").split():
            self.fallbacks += 1


def verify_html(docbook, html):
    expected = len(expressions(docbook))
    parser = MathMLCheck()
    parser.feed(html.read_text(encoding="utf-8"))
    parser.close()
    if parser.rendered != expected or parser.fallbacks:
        print(
            f"Expected {expected} MathML expressions, found {parser.rendered} "
            f"and {parser.fallbacks} raw math spans.",
            file=sys.stderr,
        )
        return 1
    print(f"Verified {expected} rendered MathML expressions.")
    return 0


def main():
    if sys.argv[1] == "--html":
        return verify_html(*map(Path, sys.argv[2:]))
    docbook, *sources = map(Path, sys.argv[1:])
    return verify_docbook(docbook, sources)


if __name__ == "__main__":
    sys.exit(main())
