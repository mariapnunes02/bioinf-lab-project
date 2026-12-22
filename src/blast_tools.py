"""BLASTp remoto com cache em data/blast/ e parsing automatico."""
import pandas as pd
from pathlib import Path
from Bio.Blast import NCBIWWW, NCBIXML

ROOT = Path(__file__).resolve().parent.parent


def run_blastp(seq, tag, db="nr", evalue=1e-5, hitlist=200, **kw):
    f = ROOT / "data" / "blast" / f"{tag}_{db}.xml"
    if f.exists():                      # carrega do cache em vez de repetir a query
        return f
    h = NCBIWWW.qblast("blastp", db, str(seq), expect=evalue, hitlist_size=hitlist, **kw)
    f.write_text(h.read())
    return f


def parse_blast(xml_file, qlen):
    rows = []
    with open(xml_file) as fh:
        rec = NCBIXML.read(fh)
    for aln in rec.alignments:
        hsp = aln.hsps[0]
        rows.append({
            "accession": aln.accession,
            "description": aln.hit_def[:110],
            "length": aln.length,
            "evalue": hsp.expect,
            "bits": hsp.bits,
            "identity_%": round(100 * hsp.identities / hsp.align_length, 1),
            "query_cov_%": round(100 * (hsp.query_end - hsp.query_start + 1) / qlen, 1),
        })
    return pd.DataFrame(rows)


def significant(df, max_e=1e-10, min_id=30, min_cov=70):
    """Decisao automatica de homologia significativa (limiares explicitos)."""
    return df[(df.evalue <= max_e) & (df["identity_%"] >= min_id) & (df["query_cov_%"] >= min_cov)]
