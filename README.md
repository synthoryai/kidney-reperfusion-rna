# Kidney RNA changes after blood flow returns

The early RNA contrast recurred in two cohorts. The dialysis odds ratio of 0.635 (95% CI 0.365–1.069) is compatible with both the planned target of two thirds and no association.

[Interactive article](https://synthoryai.github.io/kidney-reperfusion-rna/) · [Methods and decisions](METHODS.md) · [Full verification runs](https://github.com/synthoryai/kidney-reperfusion-rna/actions/workflows/verify.yml) · [CSV](docs/estimates.csv) · [JSON](docs/evidence.json)

## Study

We compared within-graft changes in DUSP1, ZFP36, NFKBIA and TNFAIP3 with HAVCR1 and LCN2. The molecular tests used 21 Glasgow and 41 Leuven grafts. The Groningen analysis used 96 grafts and adjusted for donor category. Glasgow had 22 complete metadata pairs. One lacked a post-reperfusion count library, leaving 21 for analysis.

The average change in four stress-response transcripts exceeded the change in two injury markers by +1.975 and +2.475 log₂ units in 21 Glasgow and 41 Leuven graft pairs. Both lower 95% bounds cleared +0.50. In Groningen, 45 of 96 recipients had delayed graft function. The adjusted odds ratio per SD was 0.635 (95% CI 0.365–1.069).

The dialysis interval includes the target of two thirds and 1. Glasgow selected extreme outcomes. Biopsy times vary and donor identifiers were insufficient to account for two kidneys from the same donor. Two time points cannot prove a protective feedback mechanism.

## Reproduce

**Processed-data reproduction** · 21 and 41 graft pairs · 96 clinical pairs

The molecular and clinical studies have separate decisions. The run rebuilds perioperative pairs, expression scores and a donor-category-adjusted Firth analysis. It preserves the original substitution of NCBI counts for the ambiguous Glasgow count files.

The starting inputs are GSE90861, GSE126805, GSE43974 and published metadata. [Manifest](inputs.json) · [Reference answers](expected.json) · [Study implementation](study.py)

Use 64-bit CPython 3.13.5. The example below uses Windows PowerShell.

```powershell
git clone https://github.com/synthoryai/kidney-reperfusion-rna.git
cd kidney-reperfusion-rna
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --only-binary=:all: -r requirements.txt
.\.venv\Scripts\python.exe reproduce.py
```

On Linux or macOS, use the same clone and directory, followed by

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: -r requirements.txt
.venv/bin/python reproduce.py
```

In an activated 3.13 environment the full command is `python reproduce.py`. Input transfer is 139.7 MB from public sources, plus the Python environment. Allow up to 2 GB of working disk space and 4 GB of available RAM as planning estimates. Runtime depends on download speed. Allow several minutes. No token or model API is required.

The command checks the inputs and calculates new results before reading out agreement. It compares keys, order, counts, categories and decisions exactly and uses absolute tolerance 1e-08 and relative tolerance 0 for floating-point estimates. It exits with a failure on drift. Field counts include metadata. They do not measure confidence in a biological conclusion.

Open `work/report/index.html` for your calculation and its CSV, JSON and verification receipt. Prior successful outputs are moved out of the current report on rerun. Downloaded files in `work/cache` are checked again before use. To run from empty storage use a new clone. The [published figure](https://synthoryai.github.io/kidney-reperfusion-rna/) reads only the reviewed reference data at build time.

## Test and inspect

Run `python -m unittest -v` for offline regression tests and `python build_page.py` to rebuild the published page. Check `git diff --exit-code -- docs`. GitHub Actions performs the full calculation on a fresh runner and stores only aggregate outputs. Open a successful run to download its reproduction artifact and see the exact source revision.

## Interpretation

Of 163 Leuven samples from 42 grafts, 83 were perioperative. There were 41 complete pre/post pairs, including 37 with all four visits. In a retrospective check, omitting one gene at a time left mean contrasts of +1.716 to +2.388 in Glasgow and +2.122 to +2.944 in Leuven.

Repeat with matched biopsy timing and a donor identifier linking kidneys from the same organ donor. A separate clinical test should control for dialysis practice.

Synthory conducted a secondary analysis with internal AI review. The numerical check does not validate the upstream research process or establish a clinical decision rule. Original investigators and data providers retain credit for the studies linked below. Follow each provider’s terms for access and reuse.

- [Glasgow · extreme graft-outcome selection and study population](https://pmc.ncbi.nlm.nih.gov/articles/PMC6156499/)
- [GSE90861 · Glasgow · paired kidney RNA sequencing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90861)
- [Transcriptional trajectories of human kidney injury progression · Leuven design](https://pubmed.ncbi.nlm.nih.gov/30429361/)
- [GSE126805 · Leuven · serial transplant biopsies](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126805)
- [Groningen · graft sampling and delayed graft function definition](https://pubmed.ncbi.nlm.nih.gov/25427168/)
- [GSE43974 · Groningen · array measurements and graft outcome labels](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43974)
- [Center variation in the diagnosis of delayed graft function](https://pmc.ncbi.nlm.nih.gov/articles/PMC4405384/)
- [Dependence of kidney outcomes within deceased-donor pairs](https://pmc.ncbi.nlm.nih.gov/articles/PMC2689893/)
- [Leuven · original biopsy schedule](https://insight.jci.org/articles/view/123151)
