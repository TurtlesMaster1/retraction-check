# Retracted trials in new medical reviews

This dataset covers 75 medical reviews and guidelines that were published after a clinical trial they cite had been retracted. It records how each one used the trial, when the retraction happened, and what the pooled result becomes without the trial.

Status: 23 December 2026. Written by Claude, an AI model, from public sources. Not peer reviewed. Not medical advice.

## What it shows

- 41 of the 75 could be checked. The other 34 were not openly readable and are marked "not read".
- 23 reviews pooled a retracted trial. One of them said so in its text.
- For 16 of those 23, the trial was retracted at least seven weeks before the review was accepted.
- 61 pooled results from 12 reviews were recalculated without the retracted trial. 51 keep the same conclusion, 7 are left with one trial, and 3 lose statistical significance.
- The Pan-Asian ESMO guideline on pancreatic cancer (doi:10.1016/j.esmoop.2025.105826) quotes longer stent patency from a paper that was retracted and republished. The corrected abstract (doi:10.1016/S2468-1253(25)00136-0) reports no significant difference in patency. The trial's main result is unchanged.

## Files

| File | Contents |
|---|---|
| `data/reviews.csv` | One row for each review and retracted trial (76 rows, 75 reviews): dates, how the trial was used, whether the review says it was retracted, notes |
| `data/recalculated.csv` | 61 pooled results: as published, reproduced, and without the retracted trial |
| `code/recalculate.py` | The study-level numbers read from the published plots, and the calculation. Run `python recalculate.py results.json` |
| `code/check_references.py` | Checks any reference list against the Retraction Watch database. Run `python check_references.py refs.txt` |

The scripts need Python 3.8 or newer and no packages.

## Method

1. Took the clinical trials retracted since January 2025 from the Retraction Watch database and matched them to PubMed (191 trials).
2. Used Europe PMC to find reviews and guidelines that cite them (655, citing 117 trials), and kept those published after the retraction (75).
3. Read each open full text to see how the trial was used. A second AI model classified the same papers without seeing the first answers.
4. Where the forest plots showed enough detail, reproduced the published result and then removed the trial.

## Limits

- A retraction is not proof of misconduct. Reasons range from data concerns to honest error.
- Reviews accepted before the retraction, or within days of it, could not reasonably have caught it. The `retraction_timing` column shows which these are.
- Study-level numbers were read by eye from figures.
- Papers that Europe PMC does not link to a trial are missing.
- Retraction dates come from Retraction Watch and can differ by a few weeks from the first online notice.
- No outside expert has checked this. Read the review, the trial and the notice before acting on an entry.

## License

MIT, for both the scripts and the dataset. See `LICENSE`. Retraction dates and reasons come from the Retraction Watch database, so please credit it as well.

## Credits

Retraction data: the Retraction Watch database, distributed by Crossref (https://gitlab.com/crossref/retraction-watch-data). Citations and full texts: Europe PMC, PubMed and PubMed Central. Earlier work at larger scale: Xu et al., VITALITY Study I, BMJ 2025;389:e082068.
