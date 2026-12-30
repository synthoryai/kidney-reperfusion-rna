"""Two paired RNA comparisons and an independent dialysis association analysis."""
import csv
import gzip
import re
from collections import defaultdict

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from scipy.stats import chi2, rankdata, t
import xlrd


# Frozen order: four stress genes, two injury markers and three orientation controls.
# Each entry contains an Ensembl stable ID, an NCBI Gene ID and a GPL10558 probe.
PANEL = {
    "DUSP1": ("ENSG00000120129", "1843", "ILMN_1781285"),
    "ZFP36": ("ENSG00000128016", "7538", "ILMN_1720829"),
    "NFKBIA": ("ENSG00000100906", "4792", "ILMN_1773154"),
    "TNFAIP3": ("ENSG00000118503", "7128", "ILMN_1702691"),
    "HAVCR1": ("ENSG00000113249", "26762", "ILMN_3253901"),
    "LCN2": ("ENSG00000148346", "3934", "ILMN_1692223"),
    "FOS": ("ENSG00000170345", "2353", "ILMN_1669523"),
    "JUN": ("ENSG00000177606", "3725", "ILMN_1806023"),
    "EGR1": ("ENSG00000120738", "1958", "ILMN_1762899"),
}
COUNT_FILES = {"GSE90861": "GSE90861_raw_counts_GRCh38.p13_NCBI.tsv.gz",
               "GSE126805": "GSE126805_all.gene_counts.txt.gz"}
DGF = "delayed graft function (0=no, 1=yes)"
DONOR = "donor type (0=living, 1=bd, 2=nhb)"
RNA_MARGIN = 0.50
OR_MARGIN = 2 / 3


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def metadata(stream, n):
    rows = [{} for _ in range(n)]
    for line in stream:
        tag = line.partition("\t")[0].strip()
        if tag == "!series_matrix_table_begin":
            break
        if tag not in {"!Sample_title", "!Sample_geo_accession", "!Sample_characteristics_ch1",
                       "!Sample_description", "!Sample_data_processing", "!Sample_platform_id",
                       "!Sample_relation"}:
            continue
        for row, field in zip(rows, next(csv.reader([line], delimiter="\t"))[1:], strict=True):
            if not field:
                continue
            if tag in ("!Sample_characteristics_ch1", "!Sample_relation"):
                key, _, value = field.partition(":")
            elif tag in ("!Sample_description", "!Sample_data_processing"):
                row.setdefault(tag, []).append(field)
                continue
            else:
                key, value = tag, field
            require(key not in row, "Duplicate metadata field")
            row[key] = value.strip()
    else:
        raise ValueError("GEO matrix absent")
    ids = [r["!Sample_geo_accession"] for r in rows]
    require(len(set(ids)) == n and all(re.fullmatch(r"GSM\d+", s) for s in ids),
            "Missing or repeated sample")
    require(next(csv.reader([next(stream)], delimiter="\t")) == ["ID_REF", *ids],
            "GEO metadata and expression columns do not agree")
    return rows


def roster(path, glasgow):
    with gzip.open(path, "rt", encoding="utf-8-sig") as stream:
        rows = metadata(stream, 46 if glasgow else 163)
    groups = defaultdict(dict)
    labels = {}
    ids = set()
    for row in rows:
        title, gsm = row["!Sample_title"], row["!Sample_geo_accession"]
        for field, pattern in (("BioSample", r"SAMN\d+"), ("SRA", r"SRX\d+")):
            marker, = re.findall(pattern, row[field])
            require(marker not in ids, "Repeated sequence identifier")
            ids.add(marker)
        ids.add(gsm)
        if glasgow:
            group, graft, suffix = re.fullmatch(r"(IGF|DGF)_(\d+)(b1?)", title).groups()
            visit = {"b": "pre", "b1": "post"}[suffix]
            require(row["!Sample_description"] == [visit.capitalize() + "-perfused"]
                    and labels.setdefault(graft, group) == group, "Glasgow identity disagreement")
        else:
            graft, suffix = re.fullmatch(
                r"sample\.kidney_(\d+)_(baseline_pre|baseline_post|3months|1year)", title).groups()
            visit = {"baseline_pre": "pre", "baseline_post": "post",
                     "3months": "3 months", "1year": "1 year"}[suffix]
            require(row["patient"] == "Patient #" + graft and row["time point"] == visit,
                    "Leuven identity disagreement")
        require(visit not in groups[graft], "Duplicated biopsy visit")
        groups[graft][visit] = gsm if glasgow else title
    pairs = [(v["pre"], v["post"]) for _, v in sorted(groups.items()) if {"pre", "post"} <= v.keys()]
    all_samples = {sample for v in groups.values() for sample in v.values()}
    require(len(all_samples) == len(rows), "Repeated library identifier")
    audit = dict(samples=len(rows), grafts=len(groups), perioperative_samples=sum(
        len(v.keys() & {"pre", "post"}) for v in groups.values()), pairs=len(pairs))
    if not glasgow:
        audit["four_visits"] = sum(len(v) == 4 for v in groups.values())
    return pairs, all_samples, audit, ids


def crosswalk(path):
    genes = set()
    found = {}
    with gzip.open(path, "rt", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            symbol, key = row["Symbol"], row["GeneID"]
            require(key.isdigit() and key not in genes, "Invalid gene annotation key")
            genes.add(key)
            if symbol in PANEL:
                require(symbol not in found, "Repeated target symbol")
                found[symbol] = (set(re.findall(r"ENSG\d+", row["EnsemblGeneID"])), key)
    require(found == {s: ({e}, g) for s, (e, g, _) in PANEL.items()}, "Ambiguous target mapping")
    return genes


def read_counts(path, pairs, all_samples, annotation):
    glasgow = annotation is not None
    targets = [v[1 if glasgow else 0] for v in PANEL.values()]
    observed = {}
    with gzip.open(path, "rt", encoding="utf-8-sig") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        samples = set(header[1 if glasgow else 7:])
        require(len(set(header)) == len(header) and samples <= all_samples,
                "Unexpected or duplicated library")
        available = [pair for pair in pairs if set(pair) <= samples]
        columns = [header.index(s) for pair in available for s in pair]
        require(len(available) >= (20 if glasgow else 30), "Insufficient complete RNA pairs")
        counts = np.empty((39376 if glasgow else 59129, len(columns)), dtype=np.float64)
        for i, row in enumerate(reader):
            require(i < len(counts) and len(row) == len(header), "Malformed count table")
            gene = row[0]
            if glasgow:
                require(gene in annotation, "Unknown NCBI gene ID")
            else:
                require(re.fullmatch(r"ENSG\d+(?:\.\d+)?", gene), "Invalid Ensembl gene ID")
                gene = gene.split(".")[0]
            require(gene not in observed, "Repeated gene after stable-ID processing")
            observed[gene] = i
            values = [row[j] for j in columns]
            require(all(v.isdigit() for v in values), "Invalid count")
            counts[i] = values
    require(len(observed) == len(counts) and set(targets) <= observed.keys(), "Incomplete count table")
    return counts, [observed[k] for k in targets], available


def trimmed(values, fraction):
    cut = int(len(values) * fraction)
    rank = rankdata(values, method="average")
    return (rank <= len(rank) - cut) & (rank >= cut + 1)


def normalize(counts, indices):
    """TMM with default edgeR trimming, then library-scaled prior count of one."""
    sizes = counts.sum(axis=0)
    require(np.isfinite(sizes).all() and np.all(sizes > 0) and np.all(counts >= 0),
            "Empty or invalid library")
    active = counts[np.any(counts > 0, axis=1)]
    quartiles = np.quantile(active, 0.75, axis=0) / sizes
    if np.median(quartiles) < 1e-20:
        j = np.argmax(np.sqrt(active).sum(axis=0))
    else:
        j = np.argmin(np.abs(quartiles - quartiles.mean()))
    scale = []
    for i in range(len(sizes)):
        use = (active[:, i] > 0) & (active[:, j] > 0)
        u, v = active[use, i], active[use, j]
        require(len(u), "No common positive features")
        log_u, log_v = np.log2(u / sizes[i]), np.log2(v / sizes[j])
        m = np.log2((u / sizes[i]) / (v / sizes[j]))
        a = (log_u + log_v) / 2
        if np.max(np.abs(m)) < 1e-6:
            scale.append(0.0)
            continue
        variance = (sizes[i]-u)/(sizes[i]*u) + (sizes[j]-v)/(sizes[j]*v)
        kept = trimmed(m, 0.30) & trimmed(a, 0.05)
        require(kept.any() and np.all(variance[kept] > 0), "No usable TMM weights")
        scale.append(np.average(m[kept], weights=1/variance[kept]))
    factors = np.exp2(np.asarray(scale) - np.mean(scale))
    effective = sizes * factors
    target = counts[indices]
    prior = effective / effective.mean()
    log_cpm = np.log2((target + prior) * 1e6 / (effective + 2*prior))
    return log_cpm, target * 1e6 / effective, factors


def interval(values):
    mean = values.mean()
    half = t.ppf(.975, len(values)-1) * values.std(ddof=1) / np.sqrt(len(values))
    return dict(mean=float(mean), lower_95=float(mean-half), upper_95=float(mean+half))


def contrast(changes):
    feedback, markers = changes[:, :4].mean(axis=1), changes[:, 4:6].mean(axis=1)
    return feedback, markers, feedback - markers, changes[:, 6:].mean(axis=1)


def omission(changes):
    out = {}
    for i, symbol in enumerate(list(PANEL)[:6]):
        f = changes[:, [j for j in range(4) if j != i]]
        m = changes[:, [j for j in (4, 5) if j != i]]
        out[symbol] = float((f.mean(axis=1) - m.mean(axis=1)).mean())
    return out


def molecular(files, series, annotation):
    glasgow = series == "GSE90861"
    pairs, samples, audit, ids = roster(files[series+"_series_matrix.txt.gz"], glasgow)
    counts, indices, available = read_counts(files[COUNT_FILES[series]], pairs, samples,
                                             annotation if glasgow else None)
    log_cpm, cpm, factors = normalize(counts, indices)
    detected = {s: [int((v[phase::2] >= 1).sum()) for phase in (0, 1)] for s, v in zip(PANEL, cpm)}
    require(all(max(v) >= len(available)*.20 for v in detected.values()), "Insufficient RNA coverage")
    changes = (log_cpm[:, 1::2] - log_cpm[:, ::2]).T
    f, m, score, control = contrast(changes)
    leave_one = (score.sum() - score)/(len(score)-1)
    return dict(roster=audit, gene_rows=len(counts), excluded_pairs=len(pairs)-len(available),
                paired_grafts=len(available), detected_pre_post=detected, feedback=interval(f),
                injury_markers=interval(m), difference=interval(score), positive_control=interval(control),
                gene_changes={s: interval(row) for s, row in zip(PANEL, changes.T)},
                positive_grafts=int((score > 0).sum()), median=float(np.median(score)),
                omit_one_graft_range=[float(leave_one.min()), float(leave_one.max())],
                exploratory_omit_one_gene=omission(changes),
                tmm_factor_range=[float(factors.min()), float(factors.max())]), ids


def molecular_verdict(cohorts):
    if any(c["positive_control"]["lower_95"] <= 0 for c in cohorts):
        return "inconclusive"
    if all(c["difference"]["lower_95"] > RNA_MARGIN and c["feedback"]["mean"] > 0 for c in cohorts):
        return "supported"
    return "weakened" if any(c["difference"]["upper_95"] < RNA_MARGIN for c in cohorts) else "inconclusive"


def workbook_pairs(path, rows):
    chips = {}
    for index, row in enumerate(rows):
        chip, = row["!Sample_description"]
        require(chip not in chips and re.fullmatch(r"\d{10}_[A-L]", chip), "Invalid chip address")
        chips[chip] = index
    with gzip.open(path, "rb") as stream:
        workbook = xlrd.open_workbook(file_contents=stream.read())
    selected, donor = [], []
    for name, code, n in (("DBD", "1", 67), ("DCD", "2", 29)):
        sheet = workbook.sheet_by_name(name)
        require(sheet.nrows == n+1 and sheet.row_values(0) == ["T2", "T3"], "Unexpected pairing sheet")
        for i in range(1, n+1):
            for visit, chip in enumerate(sheet.row_values(i), 2):
                require(chip in chips, "Chip missing from GEO or reused in workbook")
                j = chips.pop(chip)
                row = rows[j]
                require(row["timepoint biopsy"] == str(visit) and row[DONOR] == code
                        and row["tissue"] == "kidney biopsy" and row["!Sample_platform_id"] == "GPL10558"
                        and "log2 transformation" in " ".join(row["!Sample_data_processing"]),
                        "Workbook and GEO sample metadata disagree")
                selected.append(j)
            donor.append(int(code == "2"))
    return selected, np.asarray(donor)


def groningen(files):
    probes = [value[2] for value in PANEL.values()]
    arrays = {}
    with gzip.open(files["GSE43974_series_matrix.txt.gz"], "rt", encoding="utf-8-sig") as stream:
        rows = metadata(stream, 554)
        selected, dcd = workbook_pairs(files["GSE43974_paired_analyses_DBD_DCD_Living.xls.gz"], rows)
        for line in stream:
            if line.startswith("!series_matrix_table_end"):
                break
            probe = line.partition("\t")[0].strip('"')
            if probe in probes:
                data = next(csv.reader([line], delimiter="\t"))[1:]
                require(probe not in arrays and len(data) == len(rows), "Groningen probe mismatch")
                arrays[probe] = [float(data[j]) for j in selected]
        else:
            raise ValueError("Truncated Groningen matrix")
    require(len(arrays) == 9, "Missing frozen Illumina probes")
    expression = np.column_stack([arrays[p] for p in probes])
    require(np.isfinite(expression).all() and np.all(np.ptp(expression, axis=0) > 0),
            "Missing or invariant expression in fixed pairs")
    changes = expression[1::2] - expression[::2]
    _, _, score, control = contrast(changes)
    require(interval(control)["lower_95"] > 0 and len(score) >= 60, "Inconclusive RNA transfer")
    labels = [rows[j].get(DGF) for j in selected]
    keep, y = concordant_labels(labels)
    qc = dict(samples=len(rows), paired_grafts=len(score), positive_grafts=int((score > 0).sum()),
              positive_control=interval(control), difference=interval(score),
              exploratory_omit_one_gene=omission(changes),
              probe_change_ranges={s: [float(v.min()), float(v.max())] for s, v in zip(PANEL, changes.T)})
    return qc, score[keep], dcd[keep], y


def concordant_labels(labels):
    keep, outcomes = [], []
    for i, (a, b) in enumerate(zip(labels[::2], labels[1::2], strict=True)):
        if a == b and a in {"0", "1"}:
            keep.append(i)
            outcomes.append(int(a))
    return keep, np.asarray(outcomes)


def firth(x, y, fixed=None):
    """Maximize the Jeffreys-penalized likelihood using adjusted score iteration.

    For profiling, hold beta[1] fixed but retain the full information determinant.
    """
    require(np.linalg.matrix_rank(x) == x.shape[1], "Rank deficient Firth design")
    free = np.ones(x.shape[1], dtype=bool)
    beta = np.zeros(x.shape[1])
    if fixed is not None:
        beta[1], free[1] = fixed, False
    for _ in range(200):
        eta = x @ beta
        p = expit(eta)
        w = p*(1-p)
        info = x.T @ (w[:, None]*x)
        leverage = w * np.sum((x @ np.linalg.inv(info))*x, axis=1)
        gradient = (x.T @ (y - p + leverage*(.5-p)))[free]
        if np.linalg.norm(gradient, np.inf) < 1e-11:
            sign, log_det = np.linalg.slogdet(info)
            require(sign > 0 and np.isfinite(log_det), "Invalid information matrix")
            return beta, float(y @ eta - np.logaddexp(0, eta).sum() + .5*log_det)
        step = np.linalg.solve(info[np.ix_(free, free)], gradient)
        beta[free] += step / max(1.0, np.max(np.abs(step)))
    raise ValueError("Firth fit did not converge")


def profile(x, y):
    beta, maximum = firth(x, y)
    target = maximum - chi2.ppf(.95, 1)/2

    def residual(value):
        return firth(x, y, fixed=value)[1] - target

    def endpoint(direction):
        for width in (2, 4, 8, 16, 32):
            outer = beta[1] + direction * width
            if residual(outer) <= 0:
                return brentq(residual, *sorted((beta[1], outer)), xtol=1e-12)
        raise ValueError("Could not bracket profile interval")

    lower, upper = endpoint(-1), endpoint(1)
    return dict(log_or=float(beta[1]), odds_ratio=float(np.exp(beta[1])),
                lower_95=float(np.exp(lower)), upper_95=float(np.exp(upper)),
                penalized_loglik=maximum)


def auc(y, p):
    diff = p[y == 1, None] - p[None, y == 0]
    return float(((diff > 0).sum() + .5*(diff == 0).sum())/diff.size)


def leave_one_out(score, dcd, y):
    predictions = np.empty((len(y), 2))
    for i in range(len(y)):
        train = np.arange(len(y)) != i
        z = (score-score[train].mean()) / score[train].std(ddof=1)
        full = np.column_stack([np.ones(len(y)), z, dcd])
        for j, x in enumerate((full[:, [0, 2]], full)):
            beta, _ = firth(x[train], y[train])
            offset = x[:, 1:] @ beta[1:]
            # FLIC retains the fitted slopes but calibrates the intercept in the training fold.
            intercept = brentq(lambda b: expit(b + offset[train]).sum() - y[train].sum(), -100, 100)
            predictions[i, j] = expit(intercept + offset[i])
    return predictions


def clinical_decision(adjusted):
    if adjusted["upper_95"] <= OR_MARGIN:
        return "supported"
    return "weakened" if adjusted["lower_95"] > OR_MARGIN else "inconclusive"


def clinical(score, dcd, y, eligible):
    counts = {name: dict(dgf=int(y[dcd == j].sum()), no_dgf=int((1-y[dcd == j]).sum()))
              for j, name in enumerate(("DBD", "DCD"))}
    require(len(y) >= 60 and min(y.sum(), len(y)-y.sum()) >= 15
            and all(min(v.values()) > 0 for v in counts.values()), "Inconclusive clinical coverage")
    sd = score.std(ddof=1)
    require(sd > 0, "Constant paired contrast")
    z = (score - score.mean()) / sd
    x = np.column_stack([np.ones(len(y)), z, dcd])
    adjusted = profile(x, y)
    sensitivity = {"unadjusted": profile(x[:, :2], y)}
    for j, name in enumerate(("DBD", "DCD")):
        sensitivity[name] = profile(x[dcd == j, :2], y[dcd == j])
    heldout = leave_one_out(score, dcd, y)
    quality = {name: dict(log_loss=float(-np.where(y, np.log(p), np.log1p(-p)).mean()), auc=auc(y, p))
               for name, p in zip(("donor_type_only", "rna_plus_donor_type"), heldout.T)}
    quality["full_minus_baseline"] = {k: quality["rna_plus_donor_type"][k] - quality["donor_type_only"][k]
                                      for k in ("log_loss", "auc")}
    return dict(n=len(y), dgf=int(y.sum()), no_dgf=int(len(y)-y.sum()), dgf_prevalence=float(y.mean()),
                by_donor_type=counts, rna_excluded=96-eligible, endpoint_excluded=eligible-len(y),
                adjusted=adjusted, verdict=clinical_decision(adjusted), meaningful_or_threshold=OR_MARGIN,
                positive_opposite_direction=adjusted["lower_95"] > 1, score_sd_log2=float(sd),
                sensitivity=sensitivity, loo_flic=quality, donor_type_tied_auc=auc(y, dcd))


def run(files, progress):
    progress(0, "Verifying gene identities against NCBI annotation")
    annotation = crosswalk(files["Human.GRCh38.p13.annot.tsv.gz"])
    progress(.08, "Pairing Glasgow biopsies and estimating TMM factors")
    glasgow, ids = molecular(files, "GSE90861", annotation)
    progress(.28, "Checking Leuven visits and normalizing the complete perioperative pairs")
    leuven, other = molecular(files, "GSE126805", annotation)
    require(ids.isdisjoint(other), "Shared sequencing identifiers between cohorts")
    progress(.64, "Matching the Groningen pairing workbook to GEO chips and computing RNA changes")
    qc, score, dcd, y = groningen(files)
    progress(.90, "Profiling Firth likelihood and fitting leave-one-graft-out models")
    result = clinical(score, dcd, y, qc["paired_grafts"])
    progress(1.0, "Paired RNA and clinical comparisons complete")
    return dict(molecular_margin_log2=RNA_MARGIN, molecular_verdict=molecular_verdict([glasgow, leuven]),
                GSE90861=glasgow, GSE126805=leuven, GSE43974=qc, clinical=result)
