# Bioinformatics.CCI.io

Hands-on introduction to bioinformatics in R/RStudio for the MSc in Cancer Care Informatics (KHCC & University of Jordan). Four 3-hour sessions; every exercise is film → prompt → predict → run → check.

- Live site (after publishing): https://iyadsultan.github.io/Bioinformatics.CCI.io/
- Outline and research: CCI OneDrive `Bioinformatics_2027/course_outline.md`, `reports/`
- `session-N.md` — session pages; `r/` — notebooks, data scripts, `install.R`
- `_data/films.yml` — the 16 explainer films (status, key points); films render to `assets/films/<id>.mp4`
- `assets/data/hodgkin_synthetic.csv` — synthetic cohort built by `tools/make_synthetic_hodgkin.R` (the real KHCC file is never committed)
- `assets/SKILLS/` — selected K-Dense agent skills (MIT)

Local preview: `bundle install && bundle exec jekyll serve` (if Ruby gems fail, GitHub Pages still builds it).
