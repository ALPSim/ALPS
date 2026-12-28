#!/usr/bin/env python3
"""List the website pages that describe the files a change touches.

The ALPS website (ALPSim/alpsim.github.io) keeps .github/alps-source-map.json,
which maps glob patterns over this repository to the pages that describe those
files. Usage in CI::

    python3 .github/scripts/website_pages.py --base "$BASE" --head pr/head --comment "$PR"
    python3 .github/scripts/website_pages.py --base "$BASE" --head pr/head --site-issue "$PR"

It reads the map from the site's main branch (or --map), lists the pages whose
sources changed in base...head, leaving out the map's ignored paths (tests),
and warns about source patterns that no longer match a file at head. It writes
to the job summary when GITHUB_STEP_SUMMARY is set and to standard output
otherwise. With --comment it also keeps one comment on the PR with the list,
and with --site-issue (for a merged PR) it opens an issue in the website
repository listing the pages to check. Both use gh with GH_TOKEN. It never
fails: whether a page needs changing, and the map an update, is for the author
to decide.

Standard library only; keep compatible with Python 3.9.
"""
import argparse
import json
import os
import subprocess
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SITE_REPO = "ALPSim/alpsim.github.io"
SITE = "https://github.com/%s/blob/main/" % SITE_REPO
MAP_PATH = ".github/alps-source-map.json"
MAP_URL = "https://raw.githubusercontent.com/%s/main/%s" % (SITE_REPO, MAP_PATH)
# Finds the comment this script keeps on a PR.
MARKER = "<!-- website-pages -->"

sys.path.insert(0, str(ROOT / ".github/scripts/ci"))
from fingerprint import glob_to_regex  # noqa: E402


def git_lines(*args):
    out = subprocess.run(("git",) + args, cwd=ROOT, stdout=subprocess.PIPE, check=True).stdout
    return [line for line in out.decode("utf-8", "surrogateescape").split("\0") if line]


def gh(*args, body=None):
    out = subprocess.run(["gh", *args], input=None if body is None else json.dumps(body),
                         capture_output=True, text=True, check=True).stdout
    return json.loads(out) if out.strip() else None


def load(path=None):
    if path:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    with urllib.request.urlopen(MAP_URL, timeout=30) as response:
        return json.loads(response.read().decode("utf-8"))


def stale(page_map, files):
    """[(entry name, pattern)] for the source patterns that match none of files."""
    return [(entry["name"], pattern) for entry in page_map["entries"] for pattern in entry["sources"]
            if not any(glob_to_regex(pattern).match(f) for f in files)]


def affected(page_map, changed):
    """[(entry name, changed sources, pages)] for the entries whose sources changed."""
    ignored = [glob_to_regex(p) for p in page_map.get("ignored", [])]
    changed = [f for f in changed if not any(r.match(f) for r in ignored)]
    found = []
    for entry in page_map["entries"]:
        regexes = [glob_to_regex(p) for p in entry["sources"]]
        hits = sorted(f for f in changed if any(r.match(f) for r in regexes))
        if hits:
            found.append((entry["name"], hits, entry["pages"]))
    return found


def report(found, gone=(), for_site=False):
    """The listing as Markdown: for the PR, or, with for_site, for an issue in the website repository."""
    lines = []
    if found:
        pages = {page for _, _, entry_pages in found for page in entry_pages}
        intro = "%s changes files that %d page(s) of the ALPS website describe (from [`%s`](%s%s))." % (
            "The PR" if for_site else "This PR", len(pages), MAP_PATH, SITE, MAP_PATH)
        if not for_site:
            # On merge the workflow opens the website issue itself (--site-issue).
            intro += (" If one is now out of date, update it in "
                      "[alpsim.github.io](https://github.com/ALPSim/alpsim.github.io) (en, zh-cn and ja); "
                      "otherwise an issue there lists these pages once this PR is merged.")
        lines += ["### Website pages to check", "", intro, "",
                  "| Area | Changed %s | Pages |" % ("in ALPS" if for_site else "here"), "|---|---|---|"]
        for name, hits, entry_pages in found:
            shown = ", ".join("`%s`" % h for h in hits[:3])
            if len(hits) > 3:
                shown += " and %d more" % (len(hits) - 3)
            links = ", ".join("[%s](%scontent/en/%s)" % (page[:-3], SITE, page) for page in entry_pages)
            lines.append("| %s | %s | %s |" % (name, shown, links))
    else:
        lines.append("No website pages describe the files this PR changes.")
    if gone:
        lines += ["", "These patterns in [`%s`](%s%s) match no file %s any more; if %s moved or "
                  "removed those files, update the map in alpsim.github.io:"
                  % (MAP_PATH, SITE, MAP_PATH, "in ALPS" if for_site else "here",
                     "the PR" if for_site else "this PR"), ""]
        lines += ["- %s: `%s`" % (name, pattern) for name, pattern in gone]
    return "\n".join(lines) + "\n"


def sticky_comment(repo, pr, text):
    """Add or update this script's comment on PR pr; returns what it did.

    A PR that never touched a mapped file gets no comment. Once it has one,
    the comment follows the PR, so a push that leaves no page to check says so
    instead of leaving an old list behind."""
    comments = gh("api", "--paginate", "--slurp", "repos/%s/issues/%s/comments" % (repo, pr))
    mine = [c for page in comments for c in page
            if c["user"]["login"] == "github-actions[bot]" and c["body"].startswith(MARKER)]
    body = MARKER + "\n" + text
    if mine:
        if mine[0]["body"] == body:
            return "unchanged"
        gh("api", "-X", "PATCH", "repos/%s/issues/comments/%s" % (repo, mine[0]["id"]),
           "--input", "-", body={"body": body})
        return "updated"
    if text.startswith("No website pages"):
        return "none"
    gh("api", "-X", "POST", "repos/%s/issues/%s/comments" % (repo, pr), "--input", "-", body={"body": body})
    return "added"


def issue_title(pr):
    return "ALPS #%s: check the website pages" % pr


def issue_text(repo, pr, title, text):
    return ("%s#%s (%s) was merged and changes files that pages of this site describe. Check them "
            "against the change and update the en, zh-cn and ja pages where needed, or close this "
            "issue if nothing needs to change.\n\n%s" % (repo, pr, title, text))


def site_issue(repo, pr, text):
    """Open an issue in the website repository for merged PR pr, unless it has one already."""
    title = issue_title(pr)
    query = 'repo:%s is:issue in:title "%s"' % (SITE_REPO, title)
    if any(i["title"] == title for i in gh("api", "-X", "GET", "search/issues", "-f", "q=" + query)["items"]):
        return None
    pull = gh("api", "repos/%s/pulls/%s" % (repo, pr))
    issue = gh("api", "-X", "POST", "repos/%s/issues" % SITE_REPO, "--input", "-",
               body={"title": title, "body": issue_text(repo, pr, pull["title"], text)})
    return issue["html_url"]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--base", required=True, help="list the pages affected by base...head")
    parser.add_argument("--head", default="HEAD")
    parser.add_argument("--map", help="a local alps-source-map.json instead of the site's")
    parser.add_argument("--comment", metavar="PR", help="keep a comment with the list on this PR")
    parser.add_argument("--site-issue", metavar="PR",
                        help="open an issue in the website repository for this merged PR")
    args = parser.parse_args(argv)
    # The listing only informs, so nothing here fails the PR.
    try:
        page_map = load(args.map)
        changed = git_lines("diff", "--name-only", "-z", "--no-renames", "%s...%s" % (args.base, args.head))
        files = git_lines("ls-tree", "-r", "-z", "--name-only", args.head)
        base_files = git_lines("ls-tree", "-r", "-z", "--name-only", args.base)
    except (OSError, ValueError, subprocess.CalledProcessError) as e:
        print("::warning title=Website pages to check::no listing: %s" % e)
        return 0
    found = affected(page_map, changed)
    gone = stale(page_map, files)
    text = report(found, gone)
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a", encoding="utf-8") as f:
            f.write(text)
        if found:
            print("::notice title=Website pages to check::%d area(s) of the website describe files"
                  " this PR changes; see the job summary" % len(found))
        for name, pattern in gone:
            print("::warning title=Website source map::%s: %r matches no file; update %s in"
                  " alpsim.github.io if this PR moved it" % (name, pattern, MAP_PATH))
    else:
        sys.stdout.write(text)
    # The comment and the issue name only the patterns this PR broke; ones that
    # were stale already would otherwise show up on every PR.
    broken = [g for g in gone if g not in stale(page_map, base_files)]
    repo = os.environ.get("GITHUB_REPOSITORY", "ALPSim/ALPS")
    try:
        if args.comment:
            print("PR comment: %s" % sticky_comment(repo, args.comment, report(found, broken)))
        if args.site_issue and (found or broken):
            url = site_issue(repo, args.site_issue, report(found, broken, for_site=True))
            print("Website issue: %s" % (url or "already open"))
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as e:
        detail = getattr(e, "stderr", "") or e
        print("::warning title=Website pages to check::could not post: %s" % str(detail).strip())
    return 0


if __name__ == "__main__":
    sys.exit(main())
