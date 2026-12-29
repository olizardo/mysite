# Agent Instructions

This is the repository for my academic website, built using Quarto.
When interacting with this codebase, please adhere to the following rules:

1. **Quarto:** Remember that this site relies on Quarto. Any changes to navigation should be made in `_quarto.yml`. 
2. **Re-rendering:** Run `quarto render` or `quarto render <file/folder>` to build and test changes to the website structure or content.
3. **Data/Content Migrations:** Keep consistent formatting for migrated content (e.g. keeping YAML frontmatter clean and minimal, using the standard `.qmd` extensions).
4. **CV Generation:** The CV is a single, self-contained Quarto document. Any updates, additions, or modifications to the CV should be made directly in `cv.qmd` using standard Markdown formatting.
5. **Themes/CSS:** For aesthetic or visual adjustments, utilize the custom stylesheets (`custom.scss`, `custom-dark.scss`, and `styles.css`).

## Content conventions (2026-11-03)

- **cv.qmd:** Publications are organized as `##` sections (Books, Peer-Reviewed Articles, Book Chapters, Comments & Short Pieces, Encyclopedia Entries, etc.) with `###` period subheadings; each entry is one paragraph containing a `[doi:...](https://doi.org/...)` link, optionally followed by a replication-repo link (see below). Entries appear in reverse-chronological order within each subheading. Forthcoming entries use the pattern `*Journal*. Forthcoming.` with no DOI.
- **Verifying DOIs:** OUP pages (academic.oup.com) block direct fetches with HTTP 403. Resolve/verify book and chapter DOIs through the Crossref API instead: `https://api.crossref.org/works/<DOI>`.
- **Reading-list syllabi (e.g., `syllabi/SOCIOL204.qmd`):** Top-level `##` theme sections contain `###` group subheadings (e.g., "Concepts of Social Structure", "Cognition and Dual-Process Models"), each followed by a flat `-` bulleted list of APA-style citations. When adding or restructuring readings, group them thematically under new `###` subheadings and keep every citation verbatim.

## Replication repo links (2026-11-13)

- **CV format:** Papers with a public replication repo get `[{{< fa brands github >}} replication](https://github.com/olizardo/<repo>)` appended after the DOI link inside the entry paragraph. Use `{{< fa brands github >}}` (brands set) — plain `{{< fa github >}}` renders `fa-solid` and shows a tofu box for brand icons.
- **Finding the repo:** Match CV titles to `github.com/olizardo` repos by checking each repo's README (fetch `https://raw.githubusercontent.com/olizardo/<repo>/main/README.md`). Don't guess from repo names alone; verify HTTP 200 before linking.
- **Homepage nav:** The "Reproducible Research" dropdown in `_quarto.yml` should list all repos linked in the CV (keep in sync when adding CV replication links).
- **Pending (2026-11-16):** The CV links `olizardo/childress-lizardo-aesthetic-politics` for the Childress & Lizardo "An Impure Gaze" (*Socius*, forthcoming) entry, but the repo returned HTTP 404 at write time (not yet public). Recheck before touching that entry; create or rename the repo if the link should change.
- **Icon overlap bug (fixed 2026-11-13, do not regress):** FA's default `display: inline-block` on `<i>` collapses the glyph's advance width under `.cventry p { text-indent: -2.5rem }` in Chrome. `styles.css` forces `.cventry p i.fa-brands/-solid/-regular { display: inline }` — keep that rule.

## PDF/FontAwesome toolchain (2026-11-11)

- Quarto's fontawesome extension emits `fontawesome6` for LaTeX; system TeX Live 2022 lacks it, so FontAwesome 6 was installed manually from CTAN into the user tree (`~/texmf`, with `updmap-user --enable Map=fontawesome6.map`). If PDF rendering fails with `fontawesome6.sty not found`, re-install from `https://mirrors.ctan.org/fonts/fontawesome6.zip` (copy tex/, tfm/, type1/, map/, enc/, opentype/, doc/ into `~/texmf`, then `mktexlsr ~/texmf` + updmap-user).
- cv.qmd renders to both HTML and PDF (`_site/cv.html`, `_site/cv.pdf`); verify both after render, and check `pdffonts _site/cv.pdf` shows FontAwesome6 when icons are used.
- Verify rendered CV/pages visually with chrome-headless-shell screenshots (see user memory for the command); talls screenshots (`--window-size=1280,4600`) plus PIL crops work well for the CV's publication sections.

## Title capitalization convention (2026-11-16)

- Article, chapter, and talk titles in `cv.qmd` are sentence case: capitalize the first word and proper nouns only (CoDiNG, NetSense, NetHealth, Fitbit, Hawkes, Big Five, Erickson, etc.); after a colon, capitalize the first word of the subtitle. Verified and normalized across Publications, Invited Talks, and other quoted titles on 2026-11-16 — keep new entries in this style.
- Deliberately kept capitalized: stylized system/acronym names (SoCS, DHB, HNDS-R, "Physical Activity Trend eXtraction"), the idiom "The Ol' Ball and Chain", "Comment on <Name>" descriptors, and titles of books/reviewed works (which stay title case in italics).
- Organized-session titles in Professional Service follow sentence case too ("Recent advances in mathematical sociology"), except proper ASA section names in parentheses; session title "The making and remaking of Science..." deliberately keeps capital-S "Science" (discipline-stylization, flagged as ambiguous 2026-11-16).

## DOI coverage in cv.qmd (2026-11-16)

- Every entry in the DOI-capable venues of the publication sections (Books, Peer-Reviewed Articles, Book Chapters, Comments & Short Pieces, Encyclopedia Entries) now carries a `[doi:...](https://doi.org/...)` link; verified via the Crossref API on 2026-11-16. Forthcoming entries intentionally have no DOI.
- DOIs added this session: Sage encyclopedia entries (Habitus 10.4135/9781452276052.n152; Cultural capital 10.4135/9781412994248.n144), "Foreign terrorism" (Routledge reissue of Ciment's Social Issues in America, 10.4324/9781315700724-157), "Jean Piaget: Sociology beyond holism and individualism" (10.5040/9798216016236.ch-033, ABC-CLIO/Bloomsbury AHFE-style chapter DOI), "Impact of network connectivity and agent commitment..." (10.54941/ahfe100197 — registered under AHFE International though printed by CRC Press), "Taste and the logic of practice in Distinction" (10.13060/00380288.2014.50.3.105, replacing the JSTOR link), and Weininger & Lizardo "Introduction" in Ritual, Emotion, Violence (10.4324/9780429464157-1).
- Verified DOI-less (do not keep hunting): Bergesen & Lizardo "Terrorism and world system theory" (2002 PISM volume, print-only), "Types of terrorism by world system location" (Humboldt Journal of Social Relations, JSTOR only), Sepulvado et al. trajectory-similarity chapter, "Embodied culture as procedure" (Warde & Southerton volume), the "Mapping the architectonic" review, and all newsletter/foreword/HBR-letter/AAAI-proceedings/Connections items (venues without DOIs).
- Crossref API rate-limits (HTTP 429) under parallel webfetch bursts; space queries a few seconds apart (e.g., curl + sleep in a loop) when checking many entries.

## Session updates (2026-11-20)

- New CV replication link: Lizardo & Skiles, "Musical taste and patterns of symbolic exclusion in the United States 1993–2012" (*Poetics* 53) → `olizardo/lizardo-skiles-age-field-musical-taste` (matched by README, not repo name; `lizardo-skiles-categorical-tolerance` is the *Sociological Science* paper, `skiles-lizardo-taste-influence-paper` is a different under-review manuscript). Reproducible Research dropdown in `_quarto.yml` updated to match.

## Publish workflow (2026-11-20)

- The site is deployed by `.github/workflows/publish.yml` ("Publish to GitHub Pages"): on every push to `main` it checks out the repo, installs Quarto + TinyTeX, renders the full site, and deploys to GitHub Pages. Concurrency group `pages` cancels superseded runs, so rapid pushes are safe.
- **No local full-site renders needed for deployment:** push to `main` and let CI build. Per-file `quarto render <file>.qmd` is still the right way to check a single document locally before pushing; a full local `quarto render` is optional and slow (CV renders both HTML and PDF).

## Session updates (2026-12-02)

- **Patriotism DOI (pending resolution):** Lizardo, "Patriotism as a choice process: National pride after 9/11" (*Social Psychology Quarterly*) now carries a `[doi:10.1177/01902725261516039](https://doi.org/...)` link (added 2026-12-02 at Omar's instruction) plus its `olizardo/patriotism-choice-process` replication link. The paper is in production and the DOI did **not** resolve at write time (`doi.org` 404, no Crossref record, title search empty). Re-check it resolves and convert the entry from "*Social Psychology Quarterly*. Forthcoming." to the published form (volume/issue, year) with the replication link once it goes live.
- **`site_libs/` is now ignored, not tracked (2026-12-02).** It had been committed, so a local `quarto render` left ~99 tracked files appearing deleted in `git status` — build churn, not a real edit. Fixed by restoring the files on disk (`git checkout -- site_libs`), `git rm -r --cached site_libs`, and adding `/site_libs/` to `.gitignore` (commit `79422d8`). Do not commit `site_libs` changes; CI regenerates it. Only `/.quarto/`, `/_site/`, and `/site_libs/` are ignored — everything else, including generated top-level HTML (bio.html, index.html), still shows in `git status`.
- **`.posit/assistant/settings.json` will show as modified after assistant sessions** (its permission allowlist is edited by tool approvals). Leave it out of content commits unless asked; it is not site content.
- **Do not commit the unstaged churn blindly:** check `git status` before `git add -A`. Commit `cv.qmd` (and other content files) explicitly.
- **Deploy verification:** after a push, `gh run list` shows two runs sharing the push message (the "Publish to GitHub Pages" workflow, which is often superseded/cancelled by the `pages` concurrency group, and the "pages build and deployment" run that actually deploys). Poll on the pages-build-deployment run, then check the live page (e.g. `curl -s https://olizardo.github.io/mysite/cv.html | grep -c <needle>`); propagation can lag the successful run by up to ~a minute.
- **Before calling a publish done**, confirm both the workflow run and the pages-build-deployment run settled, since a superseded render can be cancelled mid-deploy.

## Session updates (2026-12-24)

- **Connections piece is published:** Lizardo, "A generalized approach to combining similarity and eigenvector analysis of networks," *Connections* 47(1): 78-85, doi 10.21307/connections-2026-0017 (published 2026-12-17). The CV entry (Peer-Reviewed Articles → In Press / Recent) carries the volume/pages/DOI plus its `olizardo/combining-similarity-eigenvector` replication link. **It was missing from `pubs.qmd` entirely**, despite the file's prior note that Connections items have no DOIs; it is now the lead entry of Networks → Social Network Analysis.
- **INSNA's new publisher breaks DOI conventions.** *Connections* is now published by Paradigm Publishing Services (reference-global.com) under prefix `10.21307` (registered to Exeley, Inc., Crossref member 8841). **These article DOIs are not registered with either DOI agency**: `https://doi.org/10.21307/connections-2026-0017` returns HTTP 404 at doi.org, and so does the sibling `10.21307/connections-2026-0014`; Crossref `works/` and DataCite both 404. The publisher page itself resolves fine. Until doi.org carries the handle, the CV and pubs DOI links are dead — either wait for propagation or link the publisher page directly (`https://reference-global.com/article/<doi>`) with the DOI as display text. Recheck before re-rendering.
- **Trusting the publisher page over DOI agencies:** when a reference-global.com article page shows a DOI, read volume/issue/pages from that page; the DOI URL format is `https://reference-global.com/article/10.21307/connections-YYYY-NNNN`. Note the site rate-limits scripted requests (HTTP 429) — a `curl` 429 is not a dead article, and `webfetch` succeeds where `curl` is throttled.
- **Socius piece in the CV:** Childress & Lizardo, "An impure gaze," now carries the author-supplied forthcoming DOI `10.1177/23780231261515577` while still reading "*Socius*. Forthcoming." That DOI is likewise **not yet active** (doi.org 404 at write time); convert to the published form when it goes live. The paper is **not** on `pubs.qmd` — decide whether it belongs in Culture → Measuring Culture or Culture & Inequality.
- **Replication repo READMEs should carry the citable form.** Both repos were updated: `olizardo/combining-similarity-eigenvector` (opening line now gives volume:pages:year + DOI; BibTeX gained `volume`, `number`, `pages`, `doi`) and `olizardo/childress-lizardo-aesthetic-politics` (citation blockquote gained the forthcoming DOI).
- **CRLF trap in repo READMEs (do not repeat):** the aesthetic-politics README is CRLF throughout. A `pathlib.read_text()/write_text()` round-trip silently converted it to LF and rewrote all 228 lines. Python does universal-newline translation on read and `\n` on write; use `read_bytes()`/`write_bytes()` with explicit `\r\n` on both sides. If it happens, `git reset --hard <pre-edit>` and re-apply the edit as bytes; `core.autocrlf` handling does not rescue it. Check `git diff --stat` after every README edit — a small doc change should touch a handful of lines.
- **Check for stale commits before committing content edits.** `cv.qmd` and `pubs.qmd` changes made earlier in a session can already sit inside an unrelated pre-existing commit (`b5884b6 "do it"`), leaving a clean tree and a committer with nothing to add. Run `git show origin/main:<file> | grep <needle>` to confirm the remote actually has an edit before writing a commit message about it.

## Backup infrastructure (2026-12-24)

Not site content, but this is where the machine facts live for this project. The nightly
`~/projects` backup is real and verified; do not rebuild it from scratch.

- **`projects-backup.timer` runs twice daily, 02:30 and 14:30** (second slot added
  2026-12-24). Both `OnCalendar=` lines live in one timer unit; no duplicate service exists.
  `RandomizedDelaySec=20m` and `Persistent=true`, so a run missed while the machine is off
  fires after boot — **do not read a 07:20 run as a broken timer**, that is the catch-up.
- **Retention is `--keep-daily 14 --keep-weekly 4 --keep-monthly 6`** in
  `~/.local/bin/backup-projects.sh`. Restic keeps only the newest snapshot per calendar day,
  verified empirically by `restic forget`'s printed keep-table: two runs a day yield 14 *days*
  of history, not 28 snapshots. Raising the run frequency does not deepen history by itself.
- **The job backs up two paths in one run** (`~/projects` and `~/.backups`), so `restic forget`
  prints **one keep-table per path**. Two tables is correct output, not duplication or a bug —
  an earlier session misread this as a retention problem.
- **`backup-verify.timer` is weekly, Mondays 04:00** (changed from monthly 2026-12-24). It runs
  `verify-backup.sh`: staleness, `restic check --read-data-subset=2%`, then a sample restore
  diffed byte-for-byte against live files. Log `~/.local/state/backup-verify.log`, backup log
  `~/.local/state/projects-backup.log`. A restore test only counts from this script — there is
  still no independent restore rehearsal.
- **No file watcher, deliberately.** An inotify/path unit over `~/projects` was considered and
  rejected: ~39,500 files, 28 GiB, dominated by `_site/`, `_sites/`, `.quarto/`, `site_libs/`,
  `_freeze/` and `renv/` churn (all already excluded from restic). A watcher would either fire
  on build output constantly or need a permanently maintained filter. Two calendar slots give
  the same intra-day granularity with no moving part. Do not add one without a reason that
  survives that argument.
- Restore command: `restic -r rclone:gdrive:BACKUPS/restic-projects restore latest --target /tmp/restore`.
  Password in `~/.config/restic/password` (mode 600); losing it loses the backup.

## Session updates (2026-12-28/29): Connections DOI relinked

- **DOI recheck of "In Press / Recent" (2026-12-28): 6 of 9 resolve; 3 dead.** Resolving:
  CoDiNG (IEEE TCSS), local clustering (SMR), Diversity as dominant value (ARS 52), Kinding
  culture + Functionaries (both JTSB 56), categorical tolerance (Sociological Science 13).
  Still dead at doi.org AND absent from Crossref (verified by title search — not
  misregistered, just not deposited): "An impure gaze" (Socius, forthcoming DOI), "Patriotism
  as a choice process" (SPQ), and the Connections article.
- **Connections publisher still not depositing, one month on.** The 2026-12-24 note called it
  propagation lag; after a month the `10.21307` handles remain unregistered with Crossref and
  DataCite. Treat this as Paradigm Publishing Services' standing behavior, not a delay.
  Recheck all three before the next re-render, but do not wait on it.
- **Connections link fixed (commit 496bab4, deployed and verified live).** cv.qmd and pubs.qmd
  now point at `https://reference-global.com/article/10.21307/connections-2026-0017` with the
  DOI as display text. Convert back to a doi.org link if the handle ever activates.
- **Verify-after-deploy pattern that worked:** `gh run list` for both runs settling, then
  `curl -s https://olizardo.github.io/mysite/cv.html | grep -o -E 'href="[^"]*<needle>[^"]*"'`.
