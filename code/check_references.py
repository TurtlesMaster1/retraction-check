#!/usr/bin/env python3
"""Check a reference list against the Retraction Watch database.

    python check_references.py refs.txt                  one reference per line (any style), or a .bib / .ris / JATS .xml file
    python check_references.py refs.txt --db rw.csv      use a copy of the database you already have

Matches on DOI, PubMed ID and title, so it also works when a reference has no DOI. Python 3.8+, no packages needed.
The first run downloads the database (about 70 MB) from Crossref: https://gitlab.com/crossref/retraction-watch-data
Exit code: 0 = nothing found, 1 = at least one retraction or expression of concern. Always read the notice before acting on a match.
"""
import argparse, csv, os, re, sys, urllib.request
URL = 'https://gitlab.com/crossref/retraction-watch-data/-/raw/main/retraction_watch.csv'
KINDS = ('Retraction', 'Expression of concern')
norm = lambda s: re.sub(r'[^a-z0-9]+', '', s.lower())

def load(path):
    csv.field_size_limit(10 ** 9); doi, pmid, title = {}, {}, {}
    with open(path, encoding='utf-8', errors='replace', newline='') as fh:
        for r in csv.DictReader(fh):
            if r['RetractionNature'] not in KINDS: continue
            d = r['OriginalPaperDOI'].strip().lower(); p = r['OriginalPaperPubMedID'].strip()
            t = norm(re.sub(r'^\s*retracted( article)?\s*[:.]?', '', r['Title'], flags=re.I))
            if d.startswith('10.'): doi.setdefault(d, []).append(r)
            if p not in ('', '0'): pmid.setdefault(p, []).append(r)
            if len(t) >= 45: title.setdefault(t[:45], []).append((t, r))
    return doi, pmid, title

def references(path):
    s = open(path, encoding='utf-8', errors='replace').read(); low = path.lower()
    if low.endswith('.xml'):
        refs = re.findall(r'<ref\b.*?</ref>', s, flags=re.S)
        return [re.sub(r'\s+', ' ', re.sub(r'<pub-id[^>]*"pmid"[^>]*>\s*(\d+)', r' PMID: \1 ', x)) for x in refs]
    if low.endswith('.bib'): return [x for x in re.split(r'\n(?=\s*@)', s) if x.strip()]
    if low.endswith('.ris'): return [x for x in re.split(r'\nER\s+-.*', s) if x.strip()]
    return [x for x in s.splitlines() if x.strip()]

def check(ref, doi, pmid, title):
    t = re.sub(r'<[^>]+>', ' ', ref); hits = []
    for d in re.findall(r'10\.\d{4,9}/[^\s"<>{},;\]]+', t): hits += doi.get(d.lower().rstrip('.)'), [])
    for p in re.findall(r'(?i)(?:pmid|pubmed)\W{0,4}(\d{6,9})', t): hits += pmid.get(p, [])
    n = norm(t)
    for i in range(max(0, len(n) - 44)):
        for full, r in title.get(n[i:i + 45], []):
            if full[:90] in n: hits.append(r)
    seen, out = set(), []
    for r in hits:
        k = (r['OriginalPaperPubMedID'], r['OriginalPaperDOI'], r['RetractionNature'], r['RetractionDate'])
        if k not in seen: seen.add(k); out.append(r)
    return out

def main():
    a = argparse.ArgumentParser(description='Check a reference list for retracted papers.'); a.add_argument('file'); a.add_argument('--db', default='retraction_watch.csv'); a = a.parse_args()
    if not os.path.exists(a.db):
        print('Downloading the Retraction Watch database (about 70 MB)...', file=sys.stderr); urllib.request.urlretrieve(URL, a.db + '.part'); os.replace(a.db + '.part', a.db)
    db = load(a.db); refs = references(a.file); found = 0
    for i, ref in enumerate(refs, 1):
        for r in check(ref, *db):
            found += 1; print(f"Reference {i}: {r['RetractionNature'].upper()} on {r['RetractionDate'].split(' ')[0]}\n   {r['Title'].strip()}\n   {r['Journal'].strip()}  notice: https://doi.org/{r['RetractionDOI'].strip()}\n   reasons: {r['Reason'].strip('; ').replace(';', '; ')}\n")
    print(f'{len(refs)} references checked, {found} notice(s) found.'); sys.exit(1 if found else 0)

if __name__ == '__main__': main()
