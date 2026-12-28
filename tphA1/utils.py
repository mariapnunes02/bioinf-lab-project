"""Funções auxiliares do notebook tphA1_analysis.ipynb (obtenção de dados, BLAST, motivos, figuras)."""
import os
import re
import time

import numpy as np
import requests

PREFIXOS_NAO_TAXON = {"unclassified", "uncultured", "candidatus"}
SUFIXOS_TAXON_SUPERIOR = ("ales", "aceae", "mycetes", "ota")


# ------------------------------------------------------------------ obtenção de dados (com cache)
def descarregar(url, ficheiro, timeout=60):
    """Descarrega texto para cache local (ou lê da cache se o ficheiro já existir)."""
    if not os.path.exists(ficheiro):
        resp = requests.get(url, timeout=timeout)
        resp.raise_for_status()
        with open(ficheiro, "w", encoding="utf-8") as out:
            out.write(resp.text)
        print(f"Guardado em cache: {ficheiro}")
    with open(ficheiro, "r", encoding="utf-8") as inp:
        return inp.read()


def obter_genbank(db, acesso, ficheiro):
    """Descarrega um registo GenBank (Entrez) para cache local e devolve o caminho."""
    from Bio import Entrez

    if not os.path.exists(ficheiro):
        with Entrez.efetch(db=db, id=acesso, rettype="gb", retmode="text") as handle:
            texto = handle.read()
        with open(ficheiro, "w", encoding="utf-8") as out:
            out.write(texto)
        print(f"Guardado em cache: {ficheiro}")
    return ficheiro


def ebi_job(base, params, resultado, ficheiro, email, tentativas=90, espera=10):
    """Submete um trabalho à API REST do EMBL-EBI (InterProScan, Clustal Omega...), espera
    pelo fim e guarda o resultado em cache. Devolve o texto do resultado."""
    if not os.path.exists(ficheiro):
        r = requests.post(f"{base}/run", data={"email": email, **params}, timeout=60)
        r.raise_for_status()
        job = r.text.strip()
        print(f"Trabalho EBI submetido ({job}); a aguardar...")
        estado = "UNKNOWN"
        for _ in range(tentativas):
            estado = requests.get(f"{base}/status/{job}", timeout=60).text.strip()
            if estado not in ("QUEUED", "RUNNING"):
                break
            time.sleep(espera)
        if estado != "FINISHED":
            raise RuntimeError(f"Trabalho EBI {job} terminou com estado {estado}.")
        r = requests.get(f"{base}/result/{job}/{resultado}", timeout=60)
        r.raise_for_status()
        with open(ficheiro, "w", encoding="utf-8") as out:
            out.write(r.text)
    with open(ficheiro, "r", encoding="utf-8") as inp:
        return inp.read()


# ------------------------------------------------------------------ BLAST
def e_homologo(evalue, identidade, cobertura, evalue_max=1e-5, id_min=30.0, cob_min=70.0):
    """Critério conservador de homologia (E-value, identidade % e cobertura %)."""
    return evalue <= evalue_max and identidade >= id_min and cobertura >= cob_min


def limpar_titulo_blast(titulo):
    """Extrai (descrição, organismo) do título de um hit do BLAST."""
    primeiro = titulo.split(" >")[0].strip()
    partes = primeiro.split("|")
    descricao = partes[-1].strip() if len(partes) >= 3 else primeiro
    organismos = re.findall(r"\[([^\]]+)\]", descricao)
    organismo = organismos[-1] if organismos else "n/d"
    return re.sub(r"\s*\[[^\]]+\]\s*$", "", descricao).strip(), organismo


def parse_blast(registo, n_query):
    """Converte um registo NCBIXML numa lista de dicionários (um por hit, melhor HSP)."""
    linhas = []
    for rank, aln in enumerate(registo.alignments, start=1):
        hsp = aln.hsps[0]
        desc, org = limpar_titulo_blast(aln.title)
        linhas.append({
            "rank": rank,
            "acc": aln.accession,
            "id": hsp.identities / hsp.align_length * 100,
            "cob": (hsp.query_end - hsp.query_start + 1) / n_query * 100,
            "e": hsp.expect,
            "bits": hsp.bits,
            "desc": re.sub(r"^(MULTISPECIES|MAG TPA|MAG):\s*", "", desc),
            "org": org,
        })
    return linhas


def genero_de(organismo):
    """Género de um nome de organismo, ou None se for um táxon superior (família, ordem, filo).
    Heurística: 'Pseudomonadota' ou 'Burkholderiales bacterium 8X' não são géneros."""
    partes = organismo.split()
    prefixo = False
    while partes and partes[0].lower() in PREFIXOS_NAO_TAXON:
        partes = partes[1:]
        prefixo = True
    if not partes or partes[0].endswith(SUFIXOS_TAXON_SUPERIOR):
        return None
    if len(partes) == 1:
        return partes[0] if prefixo else None
    if partes[1].lower() == "bacterium":
        return None
    return partes[0]


def selecionar_homologos(hits, n=12):
    """Um hit por género (o melhor) e, se forem mais de `n`, `n` espaçados por todo o gradiente."""
    vistos, unicos = set(), []
    for h in hits:
        g = genero_de(h["org"])
        if g and g not in vistos:
            vistos.add(g)
            unicos.append(h)
    if len(unicos) <= n:
        return unicos
    idx = sorted({round(i * (len(unicos) - 1) / (n - 1)) for i in range(n)})
    return [unicos[i] for i in idx]


def identidade_aln(a, b):
    """% de identidade nas colunas de um alinhamento em que nenhuma das sequências tem lacuna."""
    pares = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]
    return 100 * sum(x == y for x, y in pares) / len(pares)


# ------------------------------------------------------------------ motivos
def encontrar_motivo_2fe2s(sequencia, inicio_dom, fim_dom):
    """Motivo [2Fe-2S] (C-X4-C-X2-C-X28-C) no intervalo dado (1-based): (motivo, [4 posições de Cys])."""
    sub = sequencia[inicio_dom - 1 : fim_dom]
    m = re.search(r"C.{4}C.{2}C.{28}C", sub) or re.search(r"C.{4}C.{2}C.{25,35}C", sub)
    if not m:
        return None, []
    c1 = inicio_dom + m.start()
    return m.group(0), [c1, c1 + 5, c1 + 8, inicio_dom + m.end() - 1]


def intervalos_contiguos(posicoes):
    """Agrupa posições inteiras em tuplos (início, fim)."""
    blocos = []
    for p in sorted(posicoes):
        if blocos and p == blocos[-1][1] + 1:
            blocos[-1] = (blocos[-1][0], p)
        else:
            blocos.append((p, p))
    return blocos


_COMPLEMENTO = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(_COMPLEMENTO)[::-1]


def _melhor_janela(regiao, motivo):
    arr = np.frombuffer(regiao.encode(), dtype=np.uint8)
    mot = np.frombuffer(motivo.encode(), dtype=np.uint8)
    janelas = np.lib.stride_tricks.sliding_window_view(arr, len(mot))
    difs = (janelas != mot).sum(axis=1)
    i = int(difs.argmin())
    return int(difs[i]), i


def melhor_match(regiao, motivo):
    """Melhor correspondência (sem lacunas) do motivo nas duas cadeias de `regiao`, orientada
    5'->3' no sentido do gene. Devolve (diferenças, índice, cadeia, sequência do sítio,
    distância ao codão de início do extremo mais afastado do sítio)."""
    regiao = regiao.upper()
    n, L = len(motivo), len(regiao)
    d_f, i_f = _melhor_janela(regiao, motivo)
    rc = revcomp(regiao)
    d_r, i_r = _melhor_janela(rc, motivo)
    if d_f <= d_r:
        return d_f, i_f, "+", regiao[i_f : i_f + n], L - i_f
    return d_r, i_r, "-", rc[i_r : i_r + n], i_r + n


def p_valor_permutacao(regiao, motivo, n=1000, seed=1):
    """P-valor empírico: fração de regiões baralhadas (mesma composição de bases) com uma
    correspondência tão boa quanto a observada (incluindo a observada)."""
    rng = np.random.default_rng(seed)
    obs = melhor_match(regiao, motivo)[0]
    base = np.frombuffer(regiao.upper().encode(), dtype=np.uint8)
    cont = sum(melhor_match(rng.permutation(base).tobytes().decode(), motivo)[0] <= obs for _ in range(n))
    return (cont + 1) / (n + 1)


# ------------------------------------------------------------------ figuras
def _acabar(plt, ficheiro):
    plt.tight_layout()
    plt.savefig(ficheiro, dpi=200, bbox_inches="tight")
    plt.show()


def desenhar_contexto(cds, nomes, alvo, ficheiro):
    """Setas dos genes vizinhos (CDS do GenBank); `nomes` mapeia os 4 últimos dígitos do locus tag."""
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(13, 2.8))
    for f in cds:
        tag = f.qualifiers["locus_tag"][0]
        ini, fim = int(f.location.start), int(f.location.end)
        x, dx = (ini, fim - ini) if f.location.strand == 1 else (fim, ini - fim)
        ax.arrow(x, 0, dx, 0, width=0.3, head_width=0.45, head_length=min(150, abs(dx) * 0.35),
                 length_includes_head=True, facecolor="#D95F02" if tag == alvo else "#7A8B99",
                 edgecolor="#2C3E50", linewidth=0.6)
        ax.text((ini + fim) / 2, 0.35, f"{tag[-4:]}\n{nomes.get(tag[-4:], '')}", ha="center", va="bottom", fontsize=8)
    ax.set_ylim(-0.4, 1.1)
    ax.set_yticks([])
    ax.margins(x=0.04)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("Posição no contig (pb)")
    ax.set_title(f"Vizinhança genómica de {alvo} (anotações segundo Tanaka et al., 2024)")
    _acabar(plt, ficheiro)


def desenhar_plddt(plddt, dominios, cisteinas, ficheiro):
    """pLDDT por resíduo, com os domínios Pfam sombreados e as cisteínas do centro [2Fe-2S]."""
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(11, 3.2))
    for d in dominios:
        ax.axvspan(d["ini"], d["fim"], alpha=0.15, label=f"{d['acc']} ({d['ini']}–{d['fim']})")
    ax.plot(range(1, len(plddt) + 1), plddt, color="#1E293B", lw=1.3)
    ax.axhline(70, color="#B45309", ls="--", lw=0.9)
    ax.axhline(90, color="#15803D", ls="--", lw=0.9)
    ax.scatter(cisteinas, [plddt[p - 1] for p in cisteinas], color="#7C2D12", zorder=5, s=30, label="Cys [2Fe-2S]")
    ax.set(xlim=(1, len(plddt)), ylim=(0, 100), xlabel="Resíduo", ylabel="pLDDT", title="Confiança do modelo AlphaFold")
    ax.legend(ncol=4, fontsize=8, loc="lower right")
    _acabar(plt, ficheiro)


def desenhar_arvore(arvore, rotulos, destaques, ficheiro, raiz="enraizada no ponto médio"):
    """Árvore com rótulos legíveis; `destaques` = {texto: cor} para realçar folhas."""
    import matplotlib.pyplot as plt
    from Bio import Phylo

    def rot(c):
        if c.is_terminal():
            return rotulos.get(c.name, c.name)
        return f"{round(c.confidence)}" if c.confidence is not None else ""

    fig, ax = plt.subplots(figsize=(12, 7))
    Phylo.draw(arvore, axes=ax, do_show=False, show_confidence=False, label_func=rot)
    for t in ax.texts:
        for chave, cor in destaques.items():
            if chave in t.get_text():
                t.set_color(cor)
                t.set_fontweight("bold")
    ax.set(title=f"Árvore NJ (BLOSUM62, 100 bootstrap, {raiz})", xlabel="Distância (BLOSUM62)", ylabel="")
    ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    _acabar(plt, ficheiro)


# ------------------------------------------------------------------ BLAST por código, com retoma
def blast_ncbi(seq, base, ficheiro, email, hits=100, espera=60, tentativas=15):
    """BLASTp no NCBI por código, com cache. O identificador do pedido (RID) fica guardado em
    `ficheiro`.rid: se a espera for interrompida, voltar a correr retoma o mesmo pedido."""
    url, rid_f = "https://blast.ncbi.nlm.nih.gov/Blast.cgi", ficheiro + ".rid"
    if not os.path.exists(ficheiro):
        if os.path.exists(rid_f):
            with open(rid_f, encoding="utf-8") as fh:
                rid = fh.read().strip()
        else:
            r = requests.post(url, timeout=120, data={
                "CMD": "Put", "PROGRAM": "blastp", "DATABASE": base, "QUERY": seq,
                "HITLIST_SIZE": hits, "EMAIL": email, "TOOL": "tphA1_analysis"})
            r.raise_for_status()
            m = re.search(r"RID = (\S+)", r.text)
            if not m:
                raise RuntimeError("O NCBI não devolveu um RID; tentar mais tarde.")
            rid = m.group(1)
            with open(rid_f, "w", encoding="utf-8") as out:
                out.write(rid)
        print(f"BLASTp contra {base}: pedido {rid}; a aguardar...")
        for _ in range(tentativas):
            time.sleep(espera)
            r = requests.get(url, params={"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid}, timeout=120)
            r.raise_for_status()
            if "Status=READY" in r.text:
                break
            if "Status=WAITING" not in r.text:      # FAILED ou UNKNOWN (pedido expirado)
                os.remove(rid_f)
                raise RuntimeError(f"O pedido {rid} falhou ou expirou; correr de novo para o submeter outra vez.")
        else:
            raise RuntimeError(f"O pedido {rid} ainda está pendente; correr de novo para o retomar.")
        r = requests.get(url, params={"CMD": "Get", "FORMAT_TYPE": "XML", "RID": rid, "HITLIST_SIZE": hits,
                                      "DESCRIPTIONS": hits, "ALIGNMENTS": hits}, timeout=300)
        r.raise_for_status()
        if "<BlastOutput" not in r.text:
            raise RuntimeError("Resposta do NCBI sem XML; correr de novo para o retomar.")
        with open(ficheiro, "w", encoding="utf-8") as out:
            out.write(r.text)
        os.remove(rid_f)
    return ficheiro


# ------------------------------------------------------------------ contexto genómico de um homólogo
def contexto_homologo(acesso, prefixo, flanco=12000):
    """Região genómica à volta do gene de uma proteína do NCBI, via Identical Protein Groups.
    Devolve (registo GenBank, linha IPG usada) ou (None, None) se não houver coordenadas."""
    from Bio import Entrez, SeqIO

    ipg = f"{prefixo}_ipg.tsv"
    if not os.path.exists(ipg):
        with Entrez.efetch(db="protein", id=acesso, rettype="ipg", retmode="text") as h:
            texto = h.read()
        if isinstance(texto, bytes):
            texto = texto.decode("utf-8")
        with open(ipg, "w", encoding="utf-8") as out:
            out.write(texto)
    with open(ipg, encoding="utf-8") as fh:
        linhas = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    registos = [dict(zip(linhas[0], l)) for l in linhas[1:]]
    r = next((x for x in registos if x.get("Nucleotide Accession") and x.get("Start", "").isdigit()), None)
    if r is None:
        return None, None
    gb = f"{prefixo}_regiao.gb"
    if not os.path.exists(gb):
        with Entrez.efetch(db="nuccore", id=r["Nucleotide Accession"], rettype="gbwithparts", retmode="text",
                           seq_start=max(1, int(r["Start"]) - flanco), seq_stop=int(r["Stop"]) + flanco) as h:
            texto = h.read()
        with open(gb, "w", encoding="utf-8") as out:
            out.write(texto)
    return SeqIO.read(gb, "genbank"), r


def comparar_proteinas(a, b):
    """(% identidade, % cobertura de `a`) num alinhamento local BLOSUM62."""
    from Bio.Align import PairwiseAligner, substitution_matrices

    al = PairwiseAligner(mode="local", open_gap_score=-11, extend_gap_score=-1,
                         substitution_matrix=substitution_matrices.load("BLOSUM62"))
    melhor = al.align(a, b)
    if melhor.score <= 0:
        return 0.0, 0.0
    m = melhor[0]
    pares = [(x, y) for (i, f), (k, _) in zip(*m.aligned) for x, y in zip(a[i:f], b[k:k + f - i])]
    return 100 * sum(x == y for x, y in pares) / len(pares), 100 * len(pares) / len(a)


# ------------------------------------------------------------------ suporte de bootstrap
def suporte_bootstrap(arvore, replicas):
    """Suporte por BIPARTIÇÕES. As árvores NJ não têm raiz: `get_support` do Biopython compara
    clados enraizados e perde réplicas em que a mesma divisão aparece do outro lado da raiz.
    Chamar depois de enraizar, para os valores ficarem nos ramos certos."""
    todos = frozenset(t.name for t in arvore.get_terminals())
    ref = min(todos)

    def divisao(clado):
        s = frozenset(t.name for t in clado.get_terminals())
        return todos - s if ref in s else s

    replicas = list(replicas)
    contagem = {}
    for r in replicas:
        for d in {divisao(c) for c in r.get_nonterminals()}:
            contagem[d] = contagem.get(d, 0) + 1
    for c in arvore.get_nonterminals():
        d = divisao(c)
        c.confidence = 100 * contagem.get(d, 0) / len(replicas) if 2 <= len(d) <= len(todos) - 2 else None
    return arvore


# ------------------------------------------------------------------ figura da estrutura
def desenhar_estrutura(cadeia, dominios, cisteinas, ficheiro):
    """Traçado de Cα colorido por domínio (esquerda) e detalhe das Cys do centro [2Fe-2S] (direita)."""
    import matplotlib.pyplot as plt

    paleta = ["#0072B2", "#009E73", "#CC79A7", "#56B4E9"]
    num = np.array([r.id[1] for r in cadeia if "CA" in r])
    xyz = np.array([r["CA"].coord for r in cadeia if "CA" in r])
    sg = np.array([cadeia[p]["SG"].coord for p in cisteinas])
    centro = xyz.mean(axis=0)
    # orientação: eixo maior na horizontal, com as cisteínas viradas para quem vê
    eixos = np.linalg.svd(xyz - centro, full_matrices=False)[2]
    x = eixos[0]
    v = sg.mean(axis=0) - centro
    v = v - v.dot(x) * x
    v = v / np.linalg.norm(v) if np.linalg.norm(v) > 1e-6 else eixos[2]
    rot = np.array([x, np.cross(v, x), v])
    ca, s = (xyz - centro) @ rot.T, (sg - centro) @ rot.T

    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 5.5), gridspec_kw={"width_ratios": [1.7, 1]})
    cor = {n: "#B0B7BF" for n in num}
    for d, c in zip(dominios, paleta):
        cor.update({n: c for n in num if d["ini"] <= n <= d["fim"]})
        a.plot([], [], color=c, lw=4, label=f"{d['acc']} ({d['ini']}–{d['fim']})")
    a.plot([], [], color="#B0B7BF", lw=4, label="fora dos domínios")
    for i in np.argsort((ca[:-1, 2] + ca[1:, 2]) / 2):          # de trás para a frente
        if num[i + 1] == num[i] + 1:
            a.plot(ca[i:i + 2, 0], ca[i:i + 2, 1], color="white", lw=4.5, solid_capstyle="butt")
            a.plot(ca[i:i + 2, 0], ca[i:i + 2, 1], color=cor[num[i]], lw=3, solid_capstyle="round")
    a.scatter(s[:, 0], s[:, 1], s=70, color="#D95F02", edgecolor="black", zorder=1000, label="SG das Cys")
    a.annotate("centro [2Fe-2S]\n(previsto)", s[:, :2].mean(axis=0), xytext=(0.02, 0.97), textcoords="axes fraction",
               va="top", arrowprops={"arrowstyle": "-", "color": "black"}, zorder=1001)
    a.set_title("Modelo AlphaFold: traçado de Cα")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=3, fontsize=8, frameon=False)

    e2 = np.linalg.svd(sg - sg.mean(axis=0), full_matrices=False)[2]
    p2 = (sg - sg.mean(axis=0)) @ e2[:2].T                       # plano que melhor contém os 4 SG
    for i in range(len(p2)):
        for j in range(i + 1, len(p2)):
            b.plot(*zip(p2[i], p2[j]), color="#7A8B99", ls="--", lw=1)
            f = 0.5 if (i + j) % 2 else 0.35                     # evita sobrepor as diagonais
            b.text(*(p2[i] * (1 - f) + p2[j] * f), f"{np.linalg.norm(sg[i] - sg[j]):.1f} Å", fontsize=8,
                   ha="center", va="center", bbox={"fc": "white", "ec": "none", "pad": 1})
    b.scatter(p2[:, 0], p2[:, 1], s=260, color="#D95F02", edgecolor="black", zorder=5)
    for p, q in zip(cisteinas, p2):
        d = q / (np.linalg.norm(q) or 1)
        b.text(*(q + d * 1.0), f"C{p}", ha="center", va="center", fontweight="bold")
    b.margins(0.3)
    b.set_title("Distâncias SG–SG das cisteínas")
    for e in (a, b):
        e.set_aspect("equal")
        e.axis("off")
    _acabar(plt, ficheiro)


# ------------------------------------------------------------------ BLAST no EMBL-EBI (Swiss-Prot)
def blast_swissprot_ebi(seq, ficheiro, email):
    """BLASTp contra o Swiss-Prot no EMBL-EBI (espera no máximo ~10 min). Devolve os hits no mesmo
    formato que `parse_blast`; se o serviço falhar, avisa e devolve [] para o notebook continuar."""
    import json

    try:
        dados = json.loads(ebi_job("https://www.ebi.ac.uk/Tools/services/rest/ncbiblast",
                                   {"program": "blastp", "stype": "protein", "sequence": seq,
                                    "database": "uniprotkb_swissprot", "alignments": 50, "scores": 50},
                                   "json", ficheiro, email, tentativas=60))
        linhas = []
        for rank, h in enumerate(dados["hits"], start=1):
            p = h["hit_hsps"][0]
            linhas.append({
                "rank": rank, "acc": h["hit_acc"], "id": float(p["hsp_identity"]),
                "cob": (int(p["hsp_query_to"]) - int(p["hsp_query_from"]) + 1) / len(seq) * 100,
                "e": float(p["hsp_expect"]), "bits": float(p["hsp_bit_score"]),
                "desc": (h.get("hit_desc") or h.get("hit_def", "")).split(" OS=")[0], "org": h.get("hit_os") or "n/d"})
        return linhas
    except (requests.RequestException, RuntimeError, ValueError, KeyError, IndexError, TypeError) as erro:
        print(f"AVISO: Swiss-Prot não disponível ({type(erro).__name__}: {erro}). A análise continua sem ele.")
        return []
