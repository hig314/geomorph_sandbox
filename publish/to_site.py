#!/opt/anaconda3/bin/python3
"""publish/to_site.py — copy a sandbox model into the landslidescience.org checkout.

    publish/to_site.py buttressed-failure-style [--site ~/Claude_projects/landslidescience]

The site serves each model as one frozen folder at /models/<name>/ (its `modelpages` app,
docs/MODELS.md there). This writes that folder, <site>/modelpages/site/<name>/, from the
sandbox's COMMITTED files (git HEAD), never the working tree, so what is published is a
commit anyone can check out; the commit is recorded in SOURCE.json and linked from the page.
It refuses if a file it would copy has uncommitted changes.

A model is a page, its methods page, its scripts and the shared ui/ files it loads, all in
one folder (index.html, methods.html, ui/…), so models never share a ui/ file and one can be
updated without touching another. Links into the rest of the sandbox (the tier navigation,
the sandbox home) are replaced by links to /models/ and to the source on GitHub.

The site's own steps follow (commit there, test in dev, then push and deploy), in its
docs/MODELS.md.
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = "https://github.com/hig314/geomorph_sandbox"

# name -> files: published path -> sandbox path; page/methods: the two HTML files rewritten
MODELS = {
    "buttressed-failure-style": {
        "title": "Buttressed valley wall: three styles of failure under a thinning glacier",
        "dir": "d2_across",
        "files": {
            "index.html": "d2_across/buttress.html",
            "methods.html": "d2_across/buttress_methods.html",
            "buttress_model.js": "d2_across/buttress_model.js",
            "buttress_app.js": "d2_across/buttress_app.js",
            "ui/styles.css": "ui/styles.css",
            "ui/tooltip.js": "ui/tooltip.js",
            "ui/urlstate.js": "ui/urlstate.js",
            "ui/controls.js": "ui/controls.js",
            "ui/deck-embed.js": "ui/deck-embed.js",
            "ui/qr.js": "ui/qr.js",
        },
        "page": "d2_across/buttress.html",
        "methods": "d2_across/buttress_methods.html",
    },
}


def git(*args):
    return subprocess.run(["git", "-C", ROOT] + list(args), check=True, capture_output=True, text=True).stdout


def rewrite(text, src, m, commit):
    """links that point into the sandbox -> the model's own folder, /models/, GitHub"""
    short = commit[:7]
    tree = "%s/tree/%s/%s" % (REPO, commit, m["dir"])
    text = text.replace('"../ui/', '"ui/')
    text = text.replace("buttress_methods.html", "methods.html")
    if src == m["page"]:
        nav = ('<nav class="tiers">\n      <a href="/models/">models</a>\n'
               '      <a class="current" href="./">%s</a>\n'
               '      <a href="%s">source: geomorph_sandbox @ %s</a>\n    </nav>') % (m["title"], tree, short)
        text, n = re.subn(r'<nav class="tiers">.*?</nav>', nav, text, count=1, flags=re.S)
        if n != 1:
            sys.exit("no tier navigation found in %s" % src)
    elif src == m["methods"]:
        nav = ('<nav><a href="./">← back to the figure</a><a href="/models/">all models</a>'
               '<a href="%s">source @ %s</a></nav>') % (tree, short)
        text, n = re.subn(r'<nav><a href="buttress\.html">.*?</nav>', nav, text, count=1, flags=re.S)
        if n != 1:
            sys.exit("no navigation found in %s" % src)
    if src in (m["page"], m["methods"]):
        title = m["title"] + (" — methods" if src == m["methods"] else "") + " — landslidescience.org"
        text, n = re.subn(r"<title>.*?</title>", "<title>%s</title>" % title, text, count=1, flags=re.S)
        if n != 1:
            sys.exit("no <title> in %s" % src)
    if '"../' in text or "buttress.html" in text:
        sys.exit("a link out of the model's folder is left in %s" % src)
    return text


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("name", choices=sorted(MODELS))
    ap.add_argument("--site", default=os.path.expanduser("~/Claude_projects/landslidescience"))
    a = ap.parse_args()
    m = MODELS[a.name]
    srcs = sorted(set(m["files"].values()))
    dirty = git("status", "--porcelain", "--", *srcs).strip()
    if dirty:
        sys.exit("uncommitted changes in files to publish; commit them first:\n" + dirty)
    commit = git("rev-parse", "HEAD").strip()
    out = os.path.join(a.site, "modelpages", "site", a.name)
    if not os.path.isdir(os.path.join(a.site, "modelpages")):
        sys.exit("no modelpages app in " + a.site)
    if os.path.isdir(out):
        shutil.rmtree(out)
    for dst, src in sorted(m["files"].items()):
        text = git("show", "HEAD:" + src)
        if src.endswith(".html"):
            text = rewrite(text, src, m, commit)
        path = os.path.join(out, dst)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
    when = git("log", "-1", "--format=%cI", commit).strip()
    with open(os.path.join(out, "SOURCE.json"), "w") as f:
        json.dump({"repo": REPO, "commit": commit, "committed": when, "files": m["files"]}, f, indent=1)
        f.write("\n")
    print("wrote %s from geomorph_sandbox %s (%d files)" % (out, commit[:7], len(m["files"])))


if __name__ == "__main__":
    main()
