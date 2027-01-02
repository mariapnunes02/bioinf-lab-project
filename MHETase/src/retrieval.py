"""Recolha de dados scriptada e com cache (requisito do trabalho).
Cada funcao guarda o resultado em data/ e le de la se o ficheiro ja existir."""
import json, re, time
from pathlib import Path
import requests
from Bio import Entrez, SeqIO

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
UNIPROT = "https://rest.uniprot.org/uniprotkb"


def _get(url, **kw):
    r = requests.get(url, timeout=60, **kw)
    r.raise_for_status()
    return r


# ---------------- UniProt ----------------
def uniprot_search(query, size=10):
    r = _get(f"{UNIPROT}/search", params={"query": query, "format": "json", "size": size})
    return r.json()["results"]


def uniprot_entry(acc):
    f = DATA / "uniprot" / f"{acc}.json"
    if f.exists():
        return json.loads(f.read_text())
    entry = _get(f"{UNIPROT}/{acc}.json").json()
    f.write_text(json.dumps(entry, indent=1))
    return entry


def uniprot_fasta(acc):
    f = DATA / "uniprot" / f"{acc}.fasta"
    if not f.exists():
        f.write_text(_get(f"{UNIPROT}/{acc}.fasta").text)
    return next(SeqIO.parse(f, "fasta"))


def xrefs(entry, db):
    return [x["id"] for x in entry.get("uniProtKBCrossReferences", []) if x["database"] == db]


def features(entry, ftype):
    out = []
    for ft in entry.get("features", []):
        if ft["type"] == ftype:
            loc = ft["location"]
            out.append({"start": loc["start"]["value"], "end": loc["end"]["value"],
                        "description": ft.get("description", "")})
    return out


# ---------------- NCBI ----------------
def set_email(email):
    Entrez.email = email


def fetch_genpept(acc):
    f = DATA / "ncbi" / f"{acc}.gp"
    if not f.exists():
        h = Entrez.efetch(db="protein", id=acc, rettype="gp", retmode="text")
        f.write_text(h.read())
        time.sleep(0.4)
    return SeqIO.read(f, "genbank")


def coded_by(rec):
    """Devolve (acc_nucleotidico, start, end, strand) a partir do qualifier coded_by."""
    for ft in rec.features:
        if ft.type == "CDS" and "coded_by" in ft.qualifiers:
            q = ft.qualifiers["coded_by"][0]
            m = re.match(r"(complement\()?(?:join\()?([\w.]+):<?(\d+)\.\.>?(\d+)", q)
            if m:
                return m.group(2), int(m.group(3)), int(m.group(4)), -1 if m.group(1) else 1
    return None


def fetch_genomic_context(nuc_acc, start, end, flank=10000):
    s, e = max(1, start - flank), end + flank
    f = DATA / "ncbi" / f"{nuc_acc}_{s}_{e}.gb"
    if not f.exists():
        h = Entrez.efetch(db="nuccore", id=nuc_acc, rettype="gbwithparts", retmode="text",
                          seq_start=s, seq_stop=e)
        f.write_text(h.read())
        time.sleep(0.4)
    return SeqIO.read(f, "genbank"), s


def fetch_nuc_header(nuc_acc):
    """Descricao/organismo/plasmideo-cromossoma do registo completo (so cabecalho)."""
    f = DATA / "ncbi" / f"{nuc_acc}.summary.json"
    if f.exists():
        return json.loads(f.read_text())
    h = Entrez.esummary(db="nuccore", id=nuc_acc)
    s = Entrez.read(h)[0]
    out = {k: str(s.get(k, "")) for k in ("Title", "Caption", "Length", "Organism")}
    f.write_text(json.dumps(out, indent=1))
    return out


# ---------------- InterPro ----------------
def interpro_for_uniprot(acc):
    f = DATA / "interpro" / f"{acc}.json"
    if f.exists():
        return json.loads(f.read_text())
    url = f"https://www.ebi.ac.uk/interpro/api/entry/all/protein/uniprot/{acc}"
    j = _get(url, headers={"Accept": "application/json"}).json()
    f.write_text(json.dumps(j, indent=1))
    return j


# ---------------- RCSB PDB ----------------
def pdb_ids_for_uniprot(acc):
    f = DATA / "pdb" / f"{acc}_ids.json"
    if f.exists():
        return json.loads(f.read_text())
    q = {"query": {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
            "operator": "exact_match", "value": acc}},
         "return_type": "entry", "request_options": {"return_all_hits": True}}
    r = requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=q, timeout=60)
    ids = [h["identifier"] for h in r.json().get("result_set", [])] if r.status_code == 200 else []
    f.write_text(json.dumps(ids))
    return ids


def pdb_entry_info(pid):
    f = DATA / "pdb" / f"{pid}_info.json"
    if not f.exists():
        f.write_text(json.dumps(_get(f"https://data.rcsb.org/rest/v1/core/entry/{pid}").json()))
    return json.loads(f.read_text())


def download_pdb(pid):
    f = DATA / "pdb" / f"{pid}.pdb"
    if not f.exists():
        f.write_text(_get(f"https://files.rcsb.org/download/{pid}.pdb").text)
    return f
