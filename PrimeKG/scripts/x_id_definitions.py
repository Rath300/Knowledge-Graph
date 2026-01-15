"""
X_id definition utilities for PrimeKG.

This module exposes helpers to resolve a short textual definition/summary for a
PrimeKG node given its identifier on the X-side of an edge. It prioritizes MONDO
for disease concepts, then falls back to other public sources (NCBI Gene,
MedGen, Reactome, UniProt, and EBI OLS for common ontologies). As a final
best-effort fallback, it can query Wikipedia by entity name if provided.

It also provides a dictionary of human-readable definitions for common PrimeKG
edge (relation) types.
"""

from typing import Optional, Dict, Mapping, List
from urllib.parse import quote
import requests
import os


# -----------------------------
# Public relation descriptions
# -----------------------------

PRIMEKG_RELATION_DEFINITIONS: Dict[str, str] = {
    # Drug ↔ Drug
    "drug_drug": (
        "Relationship between two drugs, typically representing an interaction, "
        "co-administration pattern, or knowledge-base asserted drug–drug link."
    ),
    # Disease ↔ Disease
    "disease_disease": (
        "Association between diseases, such as comorbidity, similarity, or "
        "shared etiology/phenotype links."
    ),
    # Drug → Disease
    "indication": (
        "A drug is indicated for treatment, prevention, or management of the "
        "disease/condition."
    ),
    # Drug → Disease
    "contraindication": (
        "A drug is contraindicated for the disease/condition (use may be unsafe "
        "or not recommended)."
    ),
    # Drug → Phenotype/Effect
    "drug_effect": (
        "A drug is associated with a clinical effect or phenotype (e.g., side "
        "effect or therapeutic effect)."
    ),
    # Disease → Phenotype
    "disease_phenotype_positive": (
        "Disease is positively associated with the phenotype (sign/symptom/trait)."
    ),
    # Biological process ↔ Protein
    "bioprocess_protein": (
        "Protein participates in or is involved in the biological process (GO:BP)."
    ),
    # Protein ↔ Protein
    "protein_protein": (
        "Protein–protein interaction or association."
    ),
    # Disease ↔ Protein (Gene)
    "disease_protein": (
        "Gene/protein is associated with the disease (genetic or functional link)."
    ),
    # Drug ↔ Protein
    "drug_protein": (
        "Drug targets, modulates, or binds the protein (mechanism of action)."
    ),
    # Anatomy ↔ Protein
    "anatomy_protein_present": (
        "Protein is present/expressed in the anatomical structure or tissue."
    ),
    # Anatomy ↔ Anatomy
    "anatomy_anatomy": (
        "Anatomical relationship between structures (e.g., part-of, adjacency, or "
        "structural association)."
    ),
    # Pathway ↔ Protein
    "pathway_protein": (
        "Protein participates in the biological pathway."
    ),
    # Phenotype ↔ Phenotype
    "phenotype_phenotype": (
        "Association or similarity between phenotypes."
    ),
}


# -----------------------------
# Internal HTTP helpers
# -----------------------------

def _http_get_json(url: str, params: Optional[Dict[str, str]] = None, timeout: int = 12) -> Optional[Dict]:
    try:
        response = requests.get(url, params=params, timeout=timeout)
        if response.status_code != 200:
            return None
        return response.json()
    except Exception:
        return None


# -----------------------------
# NCBI (Gene / MedGen)
# -----------------------------

def _guess_ncbi_db(entity_type: Optional[str], entity_source: Optional[str], entity_id: str) -> Optional[str]:
    entity_type_l = (entity_type or "").lower()
    entity_source_l = (entity_source or "").lower()
    sid = str(entity_id)
    if ("gene" in entity_type_l) or ("protein" in entity_type_l) or ("ncbi gene" in entity_source_l) or (entity_source_l == "ncbi"):
        if sid.isdigit():
            return "gene"
    if sid.upper().startswith("C") and sid[1:].isdigit():
        return "medgen"
    return None


def _ncbi_esummary(db: str, id_str: str) -> Optional[Dict]:
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
    params = {"db": db, "id": id_str, "retmode": "json", "tool": "primekg"}
    return _http_get_json(url, params=params)


def _extract_definition_from_esummary(db: str, esummary_json: Dict, id_str: str) -> Optional[str]:
    try:
        result = esummary_json.get("result", {})
        rec = result.get(str(id_str), {})
        if not isinstance(rec, dict):
            return None
        if db == "gene":
            for key in ("summary", "description", "nomenclaturename"):
                value = rec.get(key)
                if value:
                    return str(value).strip()
        for key in ("definition", "summary", "description", "title"):
            value = rec.get(key)
            if value:
                return str(value).strip()
    except Exception:
        return None
    return None


# -----------------------------
# Reactome, UniProt, OLS (GO/HP/MONDO/DOID/UBERON/CHEBI)
# -----------------------------

def _reactome_definition(stable_id: str) -> Optional[str]:
    url = f"https://reactome.org/ContentService/data/query/{quote(str(stable_id))}"
    data = _http_get_json(url)
    if not data:
        return None
    record = data[0] if isinstance(data, list) and data else (data if isinstance(data, dict) else None)
    if not isinstance(record, dict):
        return None
    summ = record.get("summation")
    if isinstance(summ, list) and summ:
        text = summ[0].get("text")
        if text:
            return str(text).strip()
    if isinstance(summ, dict) and summ.get("text"):
        return str(summ.get("text")).strip()
    name = record.get("name")
    return str(name).strip() if name else None


def _uniprot_function(uniprot_id: str) -> Optional[str]:
    url = f"https://rest.uniprot.org/uniprotkb/{quote(str(uniprot_id))}.json"
    data = _http_get_json(url)
    if not data:
        return None
    for c in data.get("comments", []) or []:
        if c.get("commentType") == "FUNCTION":
            texts = c.get("texts") or []
            if texts:
                val = texts[0].get("value")
                if val:
                    return str(val).strip()
    desc = data.get("proteinDescription", {})
    rec = (desc.get("recommendedName") or {}).get("fullName") or {}
    val = rec.get("value")
    return str(val).strip() if val else None


def _ols_definition(ontology: str, term_id_or_label: str) -> Optional[str]:
    q = quote(str(term_id_or_label))
    url = f"https://www.ebi.ac.uk/ols4/api/search?q={q}&ontology={quote(ontology)}&exact=on"
    data = _http_get_json(url)
    if not data:
        return None
    docs = (data.get("response") or {}).get("docs") or []
    if not docs:
        return None
    d0 = docs[0]
    desc = d0.get("description")
    if isinstance(desc, list) and desc:
        return str(desc[0]).strip()
    if isinstance(desc, str):
        return desc.strip()
    label = d0.get("label")
    return str(label).strip() if label else None


# -----------------------------
# QuickGO (GO term definitions)
# -----------------------------

def _quickgo_definition(go_term: str) -> Optional[str]:
    """Fetch GO term definition via QuickGO if available."""
    try:
        term = go_term if go_term.upper().startswith("GO:") else f"GO:{go_term}"
        url = f"https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/{quote(term)}"
        data = _http_get_json(url)
        if not data:
            return None
        results: List[Dict] = data.get("results") or []
        if not results:
            return None
        d = results[0]
        definition = (d.get("definition") or {}).get("text")
        return str(definition).strip() if definition else None
    except Exception:
        return None


# -----------------------------
# HPO JAX API (term definitions)
# -----------------------------

def _hpo_jax_definition(hp_term: str) -> Optional[str]:
    """Fetch HPO term definition via JAX HPO API if available."""
    try:
        term = hp_term if hp_term.upper().startswith("HP:") else f"HP:{hp_term}"
        url = f"https://hpo.jax.org/api/hpo/term/{quote(term)}"
        data = _http_get_json(url)
        if not data:
            return None
        definition = data.get("definition")
        if not definition:
            # Some responses embed in 'details' or similar; be lenient
            details = data.get("details") or {}
            definition = details.get("definition")
        return str(definition).strip() if definition else None
    except Exception:
        return None


# -----------------------------
# PubChem (drug descriptions by name)
# -----------------------------

def _pubchem_description_by_name(name: str) -> Optional[str]:
    """Fetch a compound description from PubChem using a drug name."""
    try:
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{quote(name)}/description/JSON"
        data = _http_get_json(url)
        if not data:
            return None
        infos = (((data.get("InformationList") or {}).get("Information") or []) or [])
        for info in infos:
            desc = info.get("Description")
            if desc:
                return str(desc).strip()
        return None
    except Exception:
        return None


# -----------------------------
# Optional local UMLS MRDEF lookup (requires MRDEF.RRF path)
# -----------------------------

def _umls_mrdef_lookup(cui: str, mrdef_path: Optional[str]) -> Optional[str]:
    """Lookup a CUI in a local UMLS MRDEF.RRF file, returning the first definition if present.

    MRDEF.RRF fields are pipe-delimited: CUI|AUI|ATUI|SATUI|SAB|DEF|SUPPRESS|CVF
    """
    if not mrdef_path or not os.path.exists(mrdef_path):
        return None
    try:
        with open(mrdef_path, "r", encoding="utf-8", errors="ignore") as f:
            target = cui.upper()
            for line in f:
                parts = line.rstrip("\n").split("|")
                if not parts:
                    continue
                if parts[0].upper() == target and len(parts) >= 6:
                    definition = parts[5]
                    if definition:
                        return definition.strip()
    except Exception:
        return None
    return None

# -----------------------------
# Wikipedia fallback by name
# -----------------------------

def _wikipedia_summary(title: str) -> Optional[str]:
    url = f"https://en.wikipedia.org/api/rest_v1/page/summary/{quote(str(title))}"
    data = _http_get_json(url)
    if not data:
        return None
    extract = data.get("extract")
    return str(extract).strip() if extract else None


# -----------------------------
# Public resolver APIs
# -----------------------------

def get_definition_from_x_id(
    x_id: str,
    x_type: Optional[str] = None,
    x_source: Optional[str] = None,
    x_name: Optional[str] = None,
) -> Optional[str]:
    """Return a short definition/summary for a PrimeKG entity.

    Resolution order (with MONDO priority for diseases):
    1) If disease-like and MONDO id/source/label present → OLS("mondo", term)
    2) Reactome by stable id (R-HSA-...)
    3) UniProt by accession (if looks like UniProt or protein typed)
    4) OLS for common ontologies (GO, HP, DOID, UBERON, CHEBI)
    5) NCBI Gene / MedGen via ESummary
    6) Wikipedia summary by x_name (fallback)
    """
    entity_id = str(x_id).strip()
    source_l = (x_source or "").lower()
    type_l = (x_type or "").lower()

    # 1) MONDO priority for disease concepts
    if ("mondo" in source_l) or type_l == "mondo" or entity_id.upper().startswith("MONDO:"):
        term = entity_id if entity_id.upper().startswith("MONDO:") else f"MONDO:{entity_id}"
        res = _ols_definition("mondo", term)
        if res:
            return res
        # Try name-based lookup within MONDO if ID lacked prefix
        if x_name:
            res = _ols_definition("mondo", x_name)
            if res:
                return res

    # 2) Reactome entries
    if ("reactome" in source_l) or entity_id.upper().startswith("R-HSA-"):
        res = _reactome_definition(entity_id)
        if res:
            return res

    # 3) UniProt accessions
    looks_like_uniprot = (len(entity_id) in (6, 10) and entity_id[0].isalpha())
    if ("uniprot" in source_l) or (type_l == "protein" and looks_like_uniprot):
        res = _uniprot_function(entity_id)
        if res:
            return res

    # 4) Common ontologies via OLS/QuickGO/HPO by ID or label
    if any(key in source_l for key in ("go", "gene ontology")) or type_l == "go":
        term = entity_id if entity_id.upper().startswith("GO:") else f"GO:{entity_id}"
        # Prefer QuickGO
        res = _quickgo_definition(term)
        if not res:
            res = _ols_definition("go", term)
        if res:
            return res
        if x_name:
            res = _quickgo_definition(x_name)
            if not res:
                res = _ols_definition("go", x_name)
            if res:
                return res
    if any(key in source_l for key in ("hpo", "hp")) or type_l in ("hpo", "hp"):
        term = entity_id if entity_id.upper().startswith("HP:") else f"HP:{entity_id}"
        # Prefer HPO JAX API
        res = _hpo_jax_definition(term)
        if not res:
            res = _ols_definition("hp", term)
        if res:
            return res
        if x_name:
            res = _hpo_jax_definition(x_name)
            if not res:
                res = _ols_definition("hp", x_name)
            if res:
                return res
    if any(key in source_l for key in ("doid", "disease ontology")) or type_l in ("doid", "disease ontology"):
        term = entity_id if entity_id.upper().startswith("DOID:") else f"DOID:{entity_id}"
        res = _ols_definition("doid", term)
        if res:
            return res
        if x_name:
            res = _ols_definition("doid", x_name)
            if res:
                return res
    if "uberon" in source_l or type_l == "uberon":
        term = entity_id if entity_id.upper().startswith("UBERON:") else f"UBERON:{entity_id}"
        res = _ols_definition("uberon", term)
        if res:
            return res
        if x_name:
            res = _ols_definition("uberon", x_name)
            if res:
                return res
    if "chebi" in source_l or type_l == "chebi":
        term = entity_id if entity_id.upper().startswith("CHEBI:") else f"CHEBI:{entity_id}"
        res = _ols_definition("chebi", term)
        if res:
            return res
        if x_name:
            res = _ols_definition("chebi", x_name)
            if res:
                return res

    # 5) NCBI Gene / MedGen (and optional local UMLS MRDEF if CUI)
    db = _guess_ncbi_db(x_type, x_source, entity_id)
    if db:
        esum = _ncbi_esummary(db, entity_id)
        if esum:
            res = _extract_definition_from_esummary(db, esum, entity_id)
            if res:
                return res
        if db == "medgen":
            mrdef_path = os.environ.get("UMLS_MRDEF_PATH")
            if mrdef_path:
                res = _umls_mrdef_lookup(entity_id, mrdef_path)
                if res:
                    return res

    # 6) Drugs: PubChem by name (DrugBank is paywalled)
    if x_name and ("drug" in type_l or "drugbank" in source_l):
        res = _pubchem_description_by_name(x_name)
        if res:
            return res

    # 7) Wikipedia fallback by name
    if x_name:
        res = _wikipedia_summary(x_name)
        if res:
            return res

    return None


def get_definition_for_row_x(row: Mapping[str, object]) -> Optional[str]:
    """Convenience wrapper: resolve definition for X endpoint of an edge row.

    Expects keys: 'x_id', 'x_type', 'x_source', optionally 'x_name'.
    """
    return get_definition_from_x_id(
        x_id=str(row.get("x_id")),
        x_type=(None if row.get("x_type") is None else str(row.get("x_type"))),
        x_source=(None if row.get("x_source") is None else str(row.get("x_source"))),
        x_name=(None if row.get("x_name") is None else str(row.get("x_name"))),
    )


__all__ = [
    "PRIMEKG_RELATION_DEFINITIONS",
    "get_definition_from_x_id",
    "get_definition_for_row_x",
]



