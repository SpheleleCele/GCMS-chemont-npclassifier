import json
import os
import re
import time
import urllib.parse
import urllib.request
from urllib.error import HTTPError, URLError
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

OUTPUT_SUFFIX = "_ChemOnt_Hybrid.xlsx"
CACHE_FILE = "gnps2_chemont_cache.json"
LOG_FILE = "gnps2_chemont_progress.log"
REQUEST_DELAY = 0.25  # polite delay between external API calls (seconds)


def discover_input_files(directory: str = ".") -> list[str]:
    """Find input spreadsheet files (.xlsx, .xls, .csv) in working directory, excluding prior outputs."""
    if not os.path.isdir(directory):
        return []
    ignored_suffixes = ("_chemont_hybrid.xlsx", "_chemont_hybrid.xls", "_chemont_hybrid.csv")
    found = []
    for fname in sorted(os.listdir(directory)):
        fpath = os.path.join(directory, fname)
        if not os.path.isfile(fpath):
            continue
        low = fname.lower()
        if fname.startswith("~$") or low.endswith(ignored_suffixes):
            continue
        if low.endswith((".xlsx", ".xls", ".csv")):
            found.append(fpath)
    return found


def build_output_path(input_path: str) -> str:
    base, _ = os.path.splitext(input_path)
    return f"{base}{OUTPUT_SUFFIX}"


def load_workbook_sheets(input_path: str) -> dict[str, pd.DataFrame]:
    """Load all sheets from an Excel workbook, or a single 'Sheet1' table from a CSV file."""
    if str(input_path).lower().endswith(".csv"):
        return {"Sheet1": pd.read_csv(input_path)}
    xl = pd.ExcelFile(input_path)
    return {sheet: pd.read_excel(input_path, sheet_name=sheet) for sheet in xl.sheet_names}


def log_msg(msg: str, log_fh=None, inline: bool = False):
    """Write timestamped progress to terminal (stdout) and optional log file."""
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{ts}] {msg}"
    if inline:
        print(f"\r{line}", end="", flush=True)
    else:
        print(line, flush=True)
    if log_fh is not None:
        log_fh.write(line + "\n")
        log_fh.flush()


def format_duration(seconds: float) -> str:
    """Format seconds into MM:SS or HH:MM:SS."""
    seconds = max(0, int(seconds))
    hrs, rem = divmod(seconds, 3600)
    mins, secs = divmod(rem, 60)
    if hrs > 0:
        return f"{hrs:02d}:{mins:02d}:{secs:02d}"
    return f"{mins:02d}:{secs:02d}"


def fetch_json(url, timeout=20, retries=4, backoff_base=1.0, polite_delay=0.25):
    """Fetch JSON from a URL with basic retry handling."""
    if polite_delay > 0:
        time.sleep(polite_delay)

    req = urllib.request.Request(
        url,
        headers={"User-Agent": "GCMS-ChemOnt-Classifier/1.0"}
    )

    retryable_errors = (
        OSError,
        TimeoutError,
        http.client.HTTPException,
        urllib.error.URLError,
    )

    for attempt in range(retries + 1):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read().decode("utf-8", errors="replace")
                return json.loads(raw) if raw.strip() else None
        except urllib.error.HTTPError as exc:
            # Retry transient server/rate-limit codes (429, 500, 502, 503, 504)
            if exc.code in (429, 500, 502, 503, 504) and attempt < retries:
                sleep_for = backoff_base * (2 ** attempt)
                time.sleep(sleep_for)
                continue
            return None
        except retryable_errors:
            if attempt < retries:
                sleep_for = backoff_base * (2 ** attempt)
                time.sleep(sleep_for)
                continue
            return None
        except json.JSONDecodeError:
            return None
    return None


def resolve_name_to_structure(name: str) -> dict:
    """Resolve a compound name to CanonicalSMILES and InChIKey via PubChem."""
    cleaned = re.sub(r"\s+", " ", str(name)).strip()
    if not cleaned or cleaned.lower() in {"nan", "none", ""} or re.match(r"^unknown\s*\d*$", cleaned, re.I):
        return {"smiles": "", "inchikey": ""}

    candidates = [cleaned]
    stripped = re.sub(r"[-\s]+$", "", cleaned)
    if stripped != cleaned:
        candidates.append(stripped)

    # Strip common derivatization suffixes (e.g., TMS / TBDMS / 2TMS / 2TBDMS derivatives)
    de_deriv = re.sub(
        r",?\s*\d*\s*(tbdms|tms|trimethylsilyl|tert-butyldimethylsilyl)(\s+derivative|\s+ether|\s+ester)?$",
        "",
        stripped,
        flags=re.I,
    ).strip()
    if de_deriv and de_deriv not in candidates:
        candidates.append(de_deriv)

    for cand in candidates:
        encoded = urllib.parse.quote(cand)
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{encoded}/property/CanonicalSMILES,ConnectivitySMILES,InChIKey/JSON"
        data = fetch_json(url)
        if data and "PropertyTable" in data and "Properties" in data["PropertyTable"]:
            props = data["PropertyTable"]["Properties"][0]
            smiles = props.get("CanonicalSMILES") or props.get("ConnectivitySMILES") or ""
            inchikey = props.get("InChIKey") or ""
            if smiles or inchikey:
                return {"smiles": smiles, "inchikey": inchikey}
        time.sleep(REQUEST_DELAY)

    return {"smiles": "", "inchikey": ""}


def extract_tax_name(node):
    """Extract readable name from ClassyFire/GNPS2 taxonomy node (dict, str, or list)."""
    if isinstance(node, dict):
        return str(node.get("name") or "").strip()
    if isinstance(node, list) and node:
        return extract_tax_name(node[0])
    if isinstance(node, str):
        return node.strip()
    return ""


def query_gnps2_classyfire(smiles: str = "", inchikey: str = "") -> dict:
    """Query GNPS2 ClassyFire (ChemOnt) and NPClassifier (Pathway & Superclass)."""
    result = {
        "superclass": "",
        "class": "",
        "subclass": "",
        "np_pathway": "",
        "np_superclass": "",
    }

    payload = None
    if inchikey:
        url_ik = f"https://gnps-classyfire.ucsd.edu/entities/{urllib.parse.quote(inchikey)}.json"
        payload = fetch_json(url_ik)
        time.sleep(REQUEST_DELAY)

    if not payload and smiles:
        url_sm = f"https://structure.gnps2.org/classyfire?smiles={urllib.parse.quote(smiles)}"
        payload = fetch_json(url_sm)
        time.sleep(REQUEST_DELAY)

    if isinstance(payload, dict):
        result["superclass"] = extract_tax_name(payload.get("superclass")) or ", ".join(payload.get("superclass_results", []) or [])
        result["class"] = extract_tax_name(payload.get("class")) or ", ".join(payload.get("class_results", []) or [])
        result["subclass"] = extract_tax_name(payload.get("subclass")) or ", ".join(payload.get("subclass_results", []) or [])

    if smiles:
        np_url = f"https://npclassifier.gnps2.org/classify?smiles={urllib.parse.quote(smiles)}"
        np_data = fetch_json(np_url)
        time.sleep(REQUEST_DELAY)
        if isinstance(np_data, dict):
            pathways = np_data.get("pathway_results") or []
            if isinstance(pathways, list) and pathways:
                result["np_pathway"] = ", ".join(str(p) for p in pathways if p)
            superclasses = np_data.get("superclass_results") or []
            if isinstance(superclasses, list) and superclasses:
                result["np_superclass"] = ", ".join(str(s) for s in superclasses if s)

    return result


def assign_compound_class(name: str, formula: str = "", chemont_class: str = "", chemont_super: str = "") -> str:
    """First-pass structural class combining ChemOnt/ClassyFire and regex fallback."""
    name_str = str(name).strip()
    f_str = str(formula).strip()
    c_str = str(chemont_class).strip()
    s_str = str(chemont_super).strip()

    if re.search(r"phth|benzenedicarboxylic", name_str, re.I) or "phthalate" in c_str.lower():
        return "Phthalate / Plasticiser"
    if re.search(r"\bSi\b", f_str) or re.search(r"silox|silyl|spirohexanone", name_str, re.I) or "organosilicon" in s_str.lower():
        return "Siloxane / Artefact"
    if c_str:
        return c_str
    if s_str:
        return s_str

    if re.search(r"pyrrolo|pyrazine|dione|diketo|cyclo\(|peptide|gly-|ala-|val-|leu-|ile-|pro-|phe-|tyr-|trp-|ser-|thr-|cys-|met-|asn-|gln-|asp-|glu-|lys-|arg-|his-", name_str, re.I):
        return "Peptide / Diketopiperazine"
    if re.search(r"chrysophanol|anthra|anthracyclin|mitomycin|bleomycin|epothilone|trioxacarcin", name_str, re.I):
        return "Anthraquinone / Antitumor Agent"
    if re.search(r"anol$|ol$|hydroxy", name_str, re.I) and not re.search(r"phenol", name_str, re.I):
        return "Fatty Alcohol"
    if re.search(r"anal$|aldehyde", name_str, re.I):
        return "Aldehyde"
    if re.search(r"ate$|ester|oxalate", name_str, re.I):
        return "Ester"
    if re.search(r"decane|eicosane|undecane|docosene|alkane", name_str, re.I):
        return "Hydrocarbon"
    return "Other / Unclassified"


def assign_metabolite_class(
    comp_class: str,
    name: str = "",
    formula: str = "",
    chemont_super: str = "",
    chemont_class: str = "",
    np_pathway: str = "",
    np_superclass: str = "",
    tier: str = "",
    tier_reason: str = "",
) -> str:
    """Second-pass metabolite category leveraging ChemOnt/NPClassifier + Tier context."""
    name_str = str(name).strip()
    f_str = str(formula).strip()
    tier_str = str(tier).strip().upper()
    reason_str = str(tier_reason).strip().lower()
    combined_tax = f"{chemont_super} {chemont_class} {np_pathway} {np_superclass}".lower()

    if comp_class in {"Phthalate / Plasticiser", "Siloxane / Artefact"}:
        return "Contaminant / Artefact"
    if re.search(r"f|cl|br|i(?![a-z])|zr|d\d", f_str):
        return "Contaminant / Artefact"
    if "halogen" in reason_str or "silicon artefact" in reason_str or "nitro/nitroso" in reason_str:
        return "Contaminant / Artefact"

    if re.search(r"mycin|cycline|illin|oxacin|cef|penem|sulf|chloramphenicol|bacilosin|rifamycin|spiramycin|streptomycin|erythromycin|kanamycin|gentamicin|tetracycline|vancomycin", name_str, re.I):
        return "Antibiotic"
    if re.search(r"ubicin|taxel|tecan|muticin|bleomycin|epothilone|mitomycin|anthracyclin|anthraquinone|adriamycin|doxorubicin|tamoxifen", name_str, re.I):
        return "Antitumor Agent"
    if re.search(r"astaxanthin|monascin|caroten|chlorophyll|quinone|violacein|flavin|anthocyanin|porphyrin|bilirubin|melanin|pigment|rhodopsin|phycobilin", name_str, re.I):
        return "Pigment"
    if re.search(r"siderophore|zincophore|catecholat|hydroximate|hydroxamat|desferri|enterobactin|bacillibactin|ferrichrome", name_str, re.I):
        return "Chelating Compound / Siderophore"
    if re.search(r"indoleacetic|gibberellin|abscisic|cytokinin|ethylene|jasmonic|hormone|auxin|kinetin|zeatin|brassinosteroid", name_str, re.I):
        return "Growth Hormone / Plant Growth Regulator"

    if "peptide" in combined_tax or comp_class == "Peptide / Diketopiperazine" or re.search(r"peptide|gly-|ala-|val-|leu-|ile-|pro-|phe-|tyr-|trp-|ser-|thr-|cys-|met-|asn-|gln-|asp-|glu-|lys-|arg-|his-|enkephalin|bradykinin|anhydride|amide|glutathione|carnosine", name_str, re.I):
        return "Peptide (General & NRP/RiPP)"

    if "polyketide" in combined_tax or re.search(r"polyketid|macrolid|aflatoxin|resveratrol|curcumin|naphtho|ochratoxin|griseofulvin|zearalenone", name_str, re.I):
        return "Polyketide"
    if "terpenoid" in combined_tax or re.search(r"terpen|isopren|squalene|phytol|geranyl|farnesyl|pinene|limonene|camphor|taxol|stigmast|sitosterol|oleanolic|ursolic|hopane|sterol", name_str, re.I):
        return "Terpenoid"
    if "alkaloid" in combined_tax or re.search(r"alkaloid|dimetridazole|quinazolin|benzimidazol|pyridinyl|indole|quinoline|isoquinoline|caffeine|nicotine|morphine|atropine|piperine|imidaz|acridine|purine|pyrimidine", name_str, re.I):
        return "Alkaloid"
    if re.search(r"beta-lactone|\bbeta lactone\b|lactone|butanolide|valerolactone|lipstatin|orlistat", name_str, re.I):
        return "Beta-lactone"
    if re.search(r"phenol|flavon|phenylethyl|coumarate|coumarin|catechin|anthocyanidin|tannin", name_str, re.I):
        return "Secondary Metabolite (Other)"

    if comp_class in {"Fatty Alcohol", "Hydrocarbon"} or "fatty acyl" in combined_tax or "lipid" in combined_tax:
        return "Primary Metabolite / Structural Lipid"
    if re.search(r"valine|tyrosine|leucine|glycine|amino|glutam|succin|malon|butanoic|hexadecanoic|myristoyl|palmitic|stearic|alanine|serine|threonine|aspartic|proline|glucose|ribose|mannitol|glycerol", name_str, re.I):
        return "Primary Metabolite / Structural Lipid"

    if re.match(r"^unknown\s*\d*$", name_str, re.I) or ("unknown" in reason_str and tier_str == "C"):
        return "Unannotated / Unknown"

    return "Unclassified / Other Metabolite"


def resolve_column_by_index_or_name(df: pd.DataFrame, preferred_names: list, fallback_idx: int = None) -> str:
    """Resolve column name case-insensitively, falling back to 0-based positional index."""
    col_map = {str(c).strip().lower(): c for c in df.columns}
    for pname in preferred_names:
        key = pname.strip().lower()
        if key in col_map:
            return col_map[key]
    if fallback_idx is not None and 0 <= fallback_idx < len(df.columns):
        return df.columns[fallback_idx]
    return ""


def classify_dataframe(df: pd.DataFrame, cache: dict, start_time: float, log_fh, sheet_label: str) -> pd.DataFrame:
    name_col = resolve_column_by_index_or_name(df, ["NAME", "Name", "Compound"])
    if not name_col:
        log_msg(f"Skipping sheet '{sheet_label}': no compound name column ('NAME'/'Name'/'Compound') found.", log_fh)
        return df

    tier_col = resolve_column_by_index_or_name(df, ["Tier", "TIER"], fallback_idx=8)
    reason_col = resolve_column_by_index_or_name(df, ["Tier_reason", "TIER_REASON"])
    formula_col = resolve_column_by_index_or_name(df, ["Formula", "MOLECULAR FORMULA", "Molecular Formula"])

    drop_cols = [
        c for c in [
            "ChemOnt_SuperClass", "ChemOnt_Class", "ChemOnt_SubClass",
            "NP_Pathway", "NP_SuperClass", "Compound_Class", "Metabolite_Class"
        ]
        if c in df.columns
    ]
    if drop_cols:
        df = df.drop(columns=drop_cols)

    unique_names = sorted({
        str(val).strip()
        for val in df[name_col].dropna().astype(str)
        if val.strip()
    })
    total_unique = len(unique_names)
    cached_complete = sum(
        1 for n in unique_names
        if n in cache and ("np_superclass" in cache[n] or not cache[n].get("smiles"))
    )
    to_resolve = total_unique - cached_complete

    log_msg(
        f"[{sheet_label}] {len(df)} rows | {total_unique} unique names ({cached_complete} cached, {to_resolve} to query/backfill).",
        log_fh
    )

    queried_now = 0
    resolved_hits = 0
    for idx, name in enumerate(unique_names, start=1):
        entry = cache.get(name)
        needs_np_backfill = (
            entry is not None
            and bool(entry.get("smiles"))
            and "np_superclass" not in entry
        )

        if entry is not None and not needs_np_backfill:
            if entry.get("smiles") or entry.get("inchikey"):
                resolved_hits += 1
            status = "CACHED"
        elif needs_np_backfill:
            queried_now += 1
            tax = query_gnps2_classyfire(smiles=entry["smiles"], inchikey=entry.get("inchikey", ""))
            entry.update({k: v for k, v in tax.items() if v or k not in entry})
            entry.setdefault("np_superclass", tax.get("np_superclass", ""))
            cache[name] = entry
            resolved_hits += 1
            status = "BACKFILLED"
        else:
            queried_now += 1
            struct = resolve_name_to_structure(name)
            tax = query_gnps2_classyfire(smiles=struct["smiles"], inchikey=struct["inchikey"])
            cache[name] = {**struct, **tax}
            if struct.get("smiles") or struct.get("inchikey"):
                resolved_hits += 1
            status = "RESOLVED" if (struct.get("smiles") or struct.get("inchikey")) else "NO_STRUCT"

        if queried_now > 0 and queried_now % 25 == 0:
            with open(CACHE_FILE, "w", encoding="utf-8") as fh:
                json.dump(cache, fh, indent=2)

        elapsed = time.time() - start_time
        rate = idx / elapsed if elapsed > 0 else 0.0
        eta_sec = (total_unique - idx) / rate if rate > 0 else 0.0
        pct = (idx / total_unique * 100.0) if total_unique else 100.0
        short_name = (name[:42] + "...") if len(name) > 45 else name

        log_msg(
            f"[{sheet_label} {idx}/{total_unique} | {pct:5.1f}%] {status:<10} | "
            f"Elapsed: {format_duration(elapsed)} | ETA: {format_duration(eta_sec)} | {short_name}",
            log_fh,
            inline=(idx % 10 != 0 and idx != total_unique)
        )
        if idx % 10 == 0 or idx == total_unique:
            print("", flush=True)

    with open(CACHE_FILE, "w", encoding="utf-8") as fh:
        json.dump(cache, fh, indent=2)

    log_msg(
        f"[{sheet_label}] Resolved {resolved_hits}/{total_unique} unique names ({queried_now} queried/backfilled).",
        log_fh
    )

    super_list, class_list, sub_list = [], [], []
    np_pathway_list, np_superclass_list = [], []
    comp_classes, meta_classes = [], []

    for _, row in df.iterrows():
        c_name = str(row[name_col]).strip() if name_col and pd.notna(row.get(name_col)) else ""
        c_form = str(row[formula_col]).strip() if formula_col and pd.notna(row.get(formula_col)) else ""
        c_tier = str(row[tier_col]).strip() if tier_col and pd.notna(row.get(tier_col)) else ""
        c_reason = str(row[reason_col]).strip() if reason_col and pd.notna(row.get(reason_col)) else ""
        info = cache.get(c_name, {})

        s_cls = info.get("superclass", "")
        c_cls = info.get("class", "")
        sub_cls = info.get("subclass", "")
        np_pw = info.get("np_pathway", "")
        np_sc = info.get("np_superclass", "")

        super_list.append(s_cls)
        class_list.append(c_cls)
        sub_list.append(sub_cls)
        np_pathway_list.append(np_pw)
        np_superclass_list.append(np_sc)

        mapped_comp = assign_compound_class(c_name, c_form, chemont_class=c_cls, chemont_super=s_cls)
        mapped_meta = assign_metabolite_class(
            mapped_comp, c_name, c_form,
            chemont_super=s_cls, chemont_class=c_cls,
            np_pathway=np_pw, np_superclass=np_sc,
            tier=c_tier, tier_reason=c_reason
        )
        comp_classes.append(mapped_comp)
        meta_classes.append(mapped_meta)

    insert_at = df.columns.get_loc(name_col) if name_col in df.columns else 0
    if tier_col and tier_col in df.columns:
        tier_vals = df.pop(tier_col)
        df.insert(insert_at, tier_col, tier_vals)
    df.insert(insert_at, "Metabolite_Class", meta_classes)
    df.insert(insert_at, "Compound_Class", comp_classes)
    df.insert(insert_at, "NP_SuperClass", np_superclass_list)
    df.insert(insert_at, "NP_Pathway", np_pathway_list)
    df.insert(insert_at, "ChemOnt_SubClass", sub_list)
    df.insert(insert_at, "ChemOnt_Class", class_list)
    df.insert(insert_at, "ChemOnt_SuperClass", super_list)
    return df


def main() -> list[str]:
    input_files = discover_input_files(".")
    if not input_files:
        raise FileNotFoundError(
            "No input spreadsheet (.xlsx, .xls, or .csv) found in the working directory."
        )

    start_time = time.time()
    cache = {}
    if os.path.exists(CACHE_FILE):
        with open(CACHE_FILE, "r", encoding="utf-8") as fh:
            cache = json.load(fh)

    generated_outputs = []
    with open(LOG_FILE, "w", encoding="utf-8") as log_fh:
        log_msg(f"Discovered {len(input_files)} input file(s): {', '.join(os.path.basename(p) for p in input_files)}", log_fh)
        log_msg(f"Loaded {len(cache)} cached compound entries from {CACHE_FILE}", log_fh)

        for in_path in input_files:
            sheets_dict = load_workbook_sheets(in_path)
            out_path = build_output_path(in_path)
            log_msg(f"Processing '{os.path.basename(in_path)}' with {len(sheets_dict)} sheet(s): {list(sheets_dict.keys())}", log_fh)

            classified_sheets = {}
            for sheet_name, sdf in sheets_dict.items():
                classified_sheets[sheet_name] = classify_dataframe(
                    sdf, cache, start_time, log_fh, f"{os.path.basename(in_path)}::{sheet_name}"
                )

            with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
                for sheet_name, out_df in classified_sheets.items():
                    safe_sheet = str(sheet_name)[:31]
                    out_df.to_excel(writer, sheet_name=safe_sheet, index=False)

            generated_outputs.append(out_path)
            log_msg(f"Wrote output workbook: {out_path} ({len(classified_sheets)} sheet(s))", log_fh)

        total_elapsed = time.time() - start_time
        log_msg(f"All files classified in {format_duration(total_elapsed)} | Log: {LOG_FILE}", log_fh)

    return generated_outputs


PLOT_OUTPUT_DIR = "chemont_np_plots"
PLOT_ALLOWED_TIERS = None  # e.g., ["A"] or ["A", "B"]
PLOT_EXCLUDED_SOLVENTS = {
    "ethyl acetate 2", "etac 2", "etac2",
    "ethyl acetate tm", "tm 2 etac", "tm2 etac", "tm_2_etac", "ethyl acetate_tm"
}
PLOT_SOLVENT_RENAME = {
    "ethyl acetate 1": "Ethyl acetate",
    "etac 1": "Ethyl acetate",
    "etac1": "Ethyl acetate",
    "metoh+etac": "Methanol+ethyl acetate",
    "methanol+etac": "Methanol+ethyl acetate",
    "dcm": "Dichloromethane",
    "dichrolomethane": "Dichloromethane",
    "dichloromethane": "Dichloromethane",
    "hexane": "Hexane",
}
PLOT_SOLVENT_ORDER = [
    "Hexane",
    "Dichloromethane",
    "Ethyl acetate",
    "Methanol+ethyl acetate",
]
PLOT_TAXONOMY_COLS = [
    "ChemOnt_SuperClass",
    "ChemOnt_Class",
    "ChemOnt_SubClass",
    "NP_Pathway",
    "NP_SuperClass",
]


def resolve_col(df: pd.DataFrame, candidates: list, fallback_idx: int = None) -> str:
    col_map = {str(c).strip().lower(): c for c in df.columns}
    for cand in candidates:
        key = cand.strip().lower()
        if key in col_map:
            return col_map[key]
    if fallback_idx is not None and 0 <= fallback_idx < len(df.columns):
        return df.columns[fallback_idx]
    return ""


def normalize_solvent(val: str) -> str:
    s = re.sub(r"\s+", " ", str(val or "")).strip()
    low = s.lower()
    if low in PLOT_EXCLUDED_SOLVENTS:
        return ""
    if low in PLOT_SOLVENT_RENAME:
        return PLOT_SOLVENT_RENAME[low]
    return s


def find_abundance_col(df: pd.DataFrame) -> str:
    for cand in ["AREA%", "Area_pct_retained", "AREA_pct_retained", "AREA", "Area"]:
        col = resolve_col(df, [cand])
        if col:
            return col
    return ""


def save_fig(fig, base_path: str):
    fig.savefig(f"{base_path}.png", dpi=300, bbox_inches="tight")
    fig.savefig(f"{base_path}.pdf", bbox_inches="tight")
    fig.savefig(f"{base_path}.svg", bbox_inches="tight")
    plt.close(fig)


def clean_label(val, max_len: int = 45) -> str:
    s = str(val or "").strip()
    if not s or s.lower() in {"nan", "none", "null"}:
        return "Unclassified"
    return s if len(s) <= max_len else s[: max_len - 3] + "..."


def load_and_filter_data(excel_path: str) -> tuple[pd.DataFrame, str]:
    if not os.path.exists(excel_path):
        raise FileNotFoundError(f"Could not find input workbook: {excel_path}")

    sheets_dict = load_workbook_sheets(excel_path)
    frames = []
    for s_name, sdf in sheets_dict.items():
        temp = sdf.copy()
        temp["_Source_Sheet"] = s_name
        frames.append(temp)
    df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

    abbrev_col = resolve_col(df, ["Sample_sheet", "Sample sheet", "Solvent_abbrev"], fallback_idx=0)
    extract_col = resolve_col(df, ["Extract", "Solvent", "Solvent_full"], fallback_idx=1)
    tier_col = resolve_col(df, ["Tier", "TIER"], fallback_idx=8)
    meta_col = resolve_col(df, ["Metabolite_Class", "METABOLITE_CLASS"])
    sim_col = resolve_col(df, ["SIMILARITY", "Similarity"])
    abund_col = find_abundance_col(df)

    solvents = []
    for _, row in df.iterrows():
        raw_ext = str(row[extract_col]).strip() if extract_col and pd.notna(row.get(extract_col)) else ""
        raw_abb = str(row[abbrev_col]).strip() if abbrev_col and pd.notna(row.get(abbrev_col)) else ""

        if raw_ext.lower() in PLOT_EXCLUDED_SOLVENTS or raw_abb.lower() in PLOT_EXCLUDED_SOLVENTS:
            solvents.append("")
            continue

        mapped = normalize_solvent(raw_ext) if raw_ext else normalize_solvent(raw_abb)
        if not mapped and raw_abb:
            mapped = normalize_solvent(raw_abb)
        solvents.append(mapped)

    df["Solvent"] = solvents
    df = df[df["Solvent"] != ""].copy()

    if PLOT_ALLOWED_TIERS and tier_col:
        allowed_set = {str(t).strip().upper() for t in PLOT_ALLOWED_TIERS}
        df = df[df[tier_col].astype(str).str.strip().str.upper().isin(allowed_set)].copy()

    if sim_col:
        sim_vals = pd.to_numeric(df[sim_col], errors="coerce")
        if sim_vals.dropna().max() > 100:
            df = df[sim_vals >= 700].copy()
        else:
            df = df[sim_vals >= 70].copy()

    if meta_col:
        df = df[df[meta_col].astype(str).str.strip() != "Contaminant / Artefact"].copy()

    if abund_col:
        df["_abundance"] = pd.to_numeric(df[abund_col], errors="coerce").fillna(0.0)
    else:
        df["_abundance"] = 1.0

    for tcol in PLOT_TAXONOMY_COLS:
        if tcol not in df.columns:
            df[tcol] = "Unclassified"
        else:
            df[tcol] = df[tcol].fillna("Unclassified").astype(str).str.strip()
            df.loc[df[tcol].isin(["", "nan", "None", "null"]), tcol] = "Unclassified"

    return df, abund_col


def plot_stacked_bars(df: pd.DataFrame, abund_col: str):
    present_solvents = [s for s in PLOT_SOLVENT_ORDER if s in df["Solvent"].unique()]
    extra_solvents = [s for s in sorted(df["Solvent"].unique()) if s not in present_solvents]
    solvent_order = present_solvents + extra_solvents

    y_label = f"Cumulative {abund_col}" if abund_col else "Cumulative Hit Count"

    for col in PLOT_TAXONOMY_COLS:
        sub = df[df[col] != "Unclassified"].copy()
        if sub.empty:
            sub = df.copy()

        top_cats = sub.groupby(col)["_abundance"].sum().sort_values(ascending=False).head(15).index
        sub[col] = np.where(sub[col].isin(top_cats), sub[col], "Other")

        sub["_abundance"] = pd.to_numeric(sub["_abundance"], errors="coerce").astype(float)
        ctab = sub.groupby(["Solvent", col])["_abundance"].sum().unstack(fill_value=0.0)
        ctab = ctab.reindex(solvent_order, fill_value=0.0)

        fig, ax = plt.subplots(figsize=(10, 6))
        cmap = plt.cm.tab20 if len(ctab.columns) > 10 else plt.cm.tab10
        ctab.plot(
            kind="bar",
            stacked=True,
            ax=ax,
            colormap=cmap,
            edgecolor="black",
            linewidth=0.45,
            width=0.65,
        )
        ax.set_title(f"{col} Across Solvent Extracts\n(Excl. Ethyl acetate 2, Ethyl acetate TM & Contaminants)", fontweight="bold", pad=12)
        ax.set_xlabel("Solvent Extract", fontweight="bold", labelpad=8)
        ax.set_ylabel(y_label, fontweight="bold", labelpad=8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        plt.xticks(rotation=20, ha="right")
        ax.legend(title=col, bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, fontsize=8)
        plt.tight_layout()

        base = os.path.join(PLOT_OUTPUT_DIR, f"StackedBar_{col}_vs_Solvents")
        save_fig(fig, base)


def plot_horizontal_bars(df: pd.DataFrame):
    for col in PLOT_TAXONOMY_COLS:
        sub = df[df[col] != "Unclassified"].copy()
        if sub.empty:
            sub = df.copy()

        counts = sub[col].value_counts().sort_values(ascending=True).tail(25)
        labels = [clean_label(x, max_len=48) for x in counts.index]
        total = counts.sum()
        pcts = (counts / total * 100.0) if total > 0 else counts * 0.0

        fig_h = max(5.5, 0.35 * len(counts) + 1.5)
        fig, ax = plt.subplots(figsize=(10.5, fig_h))
        palette = sns.color_palette("viridis", len(counts))
        bars = ax.barh(labels, counts.values, color=palette, edgecolor="black", linewidth=0.55, height=0.68)

        max_v = counts.max() if len(counts) else 1
        for bar, cnt, pct in zip(bars, counts.values, pcts.values):
            ax.text(
                cnt + max_v * 0.015,
                bar.get_y() + bar.get_height() / 2,
                f"{int(cnt)} ({pct:.1f}%)",
                va="center",
                ha="left",
                fontsize=8,
                fontweight="bold",
                color="#222222",
            )

        ax.set_xlim(0, max_v * 1.18)
        ax.set_xlabel("Number of Identified Hits", fontweight="bold", labelpad=8)
        ax.set_ylabel(col, fontweight="bold", labelpad=8)
        ax.set_title(f"Identified {col} Categories by Hit Count\n(Excl. Ethyl acetate 2, Ethyl acetate TM & Contaminants)", fontweight="bold", pad=12)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.xaxis.grid(True, linestyle="--", alpha=0.45, color="#cccccc")
        ax.set_axisbelow(True)
        plt.tight_layout()

        base = os.path.join(PLOT_OUTPUT_DIR, f"HorizontalBar_{col}_Hits")
        save_fig(fig, base)


def render_annotated_heatmap(
    matrix: pd.DataFrame,
    title: str,
    xlabel: str,
    ylabel: str,
    cbar_label: str,
    base_path: str,
    fmt: str = ".2f",
):
    n_rows, n_cols = matrix.shape
    fig_w = max(8.5, 1.35 * n_cols + 4.5)
    fig_h = max(8.0, 0.30 * n_rows + 2.5)

    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    sns.heatmap(
        matrix,
        annot=True,
        fmt=fmt,
        cmap="YlGnBu",
        linewidths=0.6,
        linecolor="#eeeeee",
        annot_kws={"size": 7.5 if n_rows > 25 else 8.5, "color": "#111111"},
        cbar_kws={"label": cbar_label, "shrink": 0.85},
        ax=ax,
    )
    ax.set_title(title, fontweight="bold", pad=14, fontsize=11)
    ax.set_xlabel(xlabel, fontweight="bold", labelpad=10)
    ax.set_ylabel(ylabel, fontweight="bold", labelpad=10)
    plt.xticks(rotation=25, ha="right")
    plt.yticks(rotation=0)
    plt.tight_layout()
    save_fig(fig, base_path)


def plot_heatmaps(df: pd.DataFrame, abund_col: str):
    sub_hm1 = df[(df["ChemOnt_SuperClass"] != "Unclassified") & (df["NP_Pathway"] != "Unclassified")].copy()
    if sub_hm1.empty:
        sub_hm1 = df.copy()

    ct_super_np = pd.crosstab(sub_hm1["ChemOnt_SuperClass"], sub_hm1["NP_Pathway"])
    row_order1 = ct_super_np.sum(axis=1).sort_values(ascending=False).head(25).index
    col_order1 = ct_super_np.sum(axis=0).sort_values(ascending=False).index
    mat1 = ct_super_np.loc[row_order1, col_order1]
    mat1.index = [clean_label(i, 42) for i in mat1.index]
    mat1.columns = [clean_label(c, 30) for c in mat1.columns]

    render_annotated_heatmap(
        mat1,
        title="ChemOnt_SuperClass vs. NP_Pathway Hit Distribution",
        xlabel="NPClassifier Pathway",
        ylabel="ChemOnt SuperClass",
        cbar_label="Number of Hits",
        base_path=os.path.join(PLOT_OUTPUT_DIR, "Heatmap_ChemOnt_SuperClass_vs_NP_Pathway"),
        fmt="d",
    )

    present_solvents = [s for s in PLOT_SOLVENT_ORDER if s in df["Solvent"].unique()]
    extra_solvents = [s for s in sorted(df["Solvent"].unique()) if s not in present_solvents]
    solvent_order = present_solvents + extra_solvents

    sub_hm2 = df[df["NP_SuperClass"] != "Unclassified"].copy()
    if sub_hm2.empty:
        sub_hm2 = df.copy()

    piv2 = sub_hm2.pivot_table(
        index="NP_SuperClass",
        columns="Solvent",
        values="_abundance",
        aggfunc="mean",
        fill_value=0.0,
    )
    piv2 = piv2.reindex(columns=solvent_order, fill_value=0.0)
    top40_idx = piv2.max(axis=1).sort_values(ascending=False).head(40).index
    mat2 = piv2.loc[top40_idx]
    mat2.index = [clean_label(i, 45) for i in mat2.index]

    metric_label = f"Mean {abund_col}" if abund_col else "Mean Hit Count"
    render_annotated_heatmap(
        mat2,
        title="Top 40 NP_SuperClass Across Solvent Extracts",
        xlabel="Solvent Extract",
        ylabel="NPClassifier SuperClass (Top 40)",
        cbar_label=metric_label,
        base_path=os.path.join(PLOT_OUTPUT_DIR, "Heatmap_Top40_NP_SuperClass_vs_Solvents"),
        fmt=".2f" if abund_col else ".1f",
    )


def run_chemont_np_plots(excel_paths: list[str] | None = None):
    """Apply matplotlib styling inside the plotting step and generate plots across all sheets/files."""
    if not excel_paths:
        excel_paths = [build_output_path(p) for p in discover_input_files(".")]

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "figure.dpi": 300,
    })

    os.makedirs(PLOT_OUTPUT_DIR, exist_ok=True)
    combined_frames = []
    abund_col = ""
    for path in excel_paths:
        if os.path.exists(path):
            sub_df, detected_abund = load_and_filter_data(excel_path=path)
            if detected_abund and not abund_col:
                abund_col = detected_abund
            sub_df["_Source_File"] = os.path.basename(path)
            combined_frames.append(sub_df)

    if not combined_frames:
        print("No classified workbooks found for plotting.")
        return

    df = pd.concat(combined_frames, ignore_index=True)
    print(f"Loaded {len(df)} filtered rows across {len(excel_paths)} workbook(s) -> saving plots to '{PLOT_OUTPUT_DIR}/'")
    plot_stacked_bars(df, abund_col)
    plot_horizontal_bars(df)
    plot_heatmaps(df, abund_col)
    print("All plots generated successfully.")


if __name__ == "__main__":
    outputs = main()
    run_chemont_np_plots(outputs)
