# PETase de *Pseudideonella sakaiensis* 201-F6

Autora: Maria Nunes (PG63231)

Trabalho prático de Laboratórios de Bioinformática 2026/2027, Mestrado em Bioinformática, Universidade do Minho.

Esta pasta contém a análise de um dos genes do grupo: o que codifica a PETase, a poli(tereftalato de etileno) hidrolase (EC 3.1.1.101).

| | |
|---|---|
| Organismo | *Pseudideonella sakaiensis* 201-F6 (antes *Ideonella sakaiensis*) |
| Gene | `ABFT21_17780`, no cromossoma `CP166677.1` (montagem `GCF_056715965.1`) |
| Proteína | `WP_054022242.1` (NCBI), [`A0A0K8P6T7`](https://www.uniprot.org/uniprotkb/A0A0K8P6T7/entry) (UniProt, entrada revista) |
| Artigo que descreve a atividade | [PubMed 26965627](https://pubmed.ncbi.nlm.nih.gov/26965627/) |

## O que faz o notebook

Todo o trabalho está em [`PETase_analise_completa.ipynb`](PETase_analise_completa.ipynb):

1. Identificação do gene na montagem e validação da proteína
2. Contexto genómico (genes vizinhos, operão, elementos móveis)
3. Referências cruzadas e registos GenPept
4. Homologia com BLAST (`swissprot`, `pdb` e `nr`) e verificação da tríade catalítica em todos os hits (4.12)
5. Registo UniProt
6. Domínios e famílias (InterPro) e recálculo do E-value do Pfam com o HMMER (6.5)
7. Estrutura (PDB e AlphaFold)
8. Alinhamento múltiplo (MAFFT e, em 8.7, Clustal Omega) e filogenia: árvores Neighbor-Joining e de máxima verosimilhança (IQ-TREE, 8.8), comparadas entre si (8.9) e com a taxonomia (8.10), e as suas figuras (8.11 e 8.12)
9. Propriedades da proteína e localização prevista (9.2)
10. Regulação
11. Variantes naturais e de laboratório
12. Linha para a tabela da turma

A interpretação dos resultados é apresentada num documento à parte.

## Como correr

É preciso ter o conda instalado. Dentro desta pasta:

```bash
conda env create -f environment.yml
conda activate petase
jupyter notebook PETase_analise_completa.ipynb
```

No Jupyter, escolher *Kernel → Restart Kernel and Run All Cells*.

O `environment.yml` já instala os quatro programas externos: MAFFT, Clustal Omega, IQ-TREE e HMMER. Em alternativa, `pip install -r requirements.txt` instala só os pacotes de Python; quando os programas faltam, o notebook corre a partir dos ficheiros guardados em `data/`.

Os resultados demorados, como o BLAST, estão guardados em `data/` e o notebook carrega-os. Com esses ficheiros presentes, o notebook corre sem internet. Para repetir uma consulta, apaga-se o ficheiro correspondente e corre-se de novo, com ligação à internet.

Antes de correr o notebook de raiz, é preciso definir a variável de ambiente `ENTREZ_EMAIL` com um endereço de contacto (por exemplo, `export ENTREZ_EMAIL="nome@exemplo.pt"`, antes de abrir o Jupyter), porque o NCBI exige identificação. Com os ficheiros guardados em `data/`, não é preciso.

## Estrutura de pastas

```text
PETase/
├── PETase_analise_completa.ipynb   notebook com código, resultados e explicações
├── environment.yml                 ambiente conda (inclui os programas externos)
├── requirements.txt                só os pacotes de Python
├── data/
│   ├── raw/                        dados tal como vêm das bases de dados
│   │   ├── genbank/  genpept/      registos do NCBI
│   │   ├── blast/                  resultados do BLAST (XML)
│   │   ├── uniprot/  interpro/     registos do UniProt e do InterPro
│   │   ├── pfam/                   modelo do Pfam e sequências para o HMMER
│   │   ├── pdb/                    estruturas do PDB e modelo do AlphaFold
│   │   └── taxonomy_lineages.json  taxonomia dos organismos
│   └── processed/                  sequências, alinhamentos, árvore ML e resultado do HMMER
└── results/                        tabelas (CSV), árvore (Newick) e figuras (PNG), por secção
```

## Ficheiros produzidos

| Ficheiro | Conteúdo |
|---|---|
| `data/raw/genbank/GCF_056715965.1_genomic.gb` | Montagem completa (cromossoma e plasmídeo) em formato GenBank |
| `data/raw/genpept/<acesso>.gp` | Registos GenPept das versões da proteína |
| `data/raw/blast/PETase_blastp_<base>_e1e-05_h<n>.xml` | Resultado BLAST em XML (cache), uma pesquisa por ficheiro. |
| `data/processed/protein/PETase.faa` | Proteína de referência `WP_054022242.1` |
| `data/processed/nucleotide/PETase_GCF_056715965.1.fna` | DNA da PETase na montagem nova |
| `results/genbank/genbank_CDS.csv` | Tabela de todas as CDS da montagem |
| `results/genbank/petase_window.csv` | Janela de genes à volta da PETase, com cadeia e distâncias |
| `results/genbank/petase_mobile_elements.csv` | Elementos associados a mobilidade no replicão |
| `results/genbank/conteudo_gc.csv` | Conteúdo em GC da PETase, dos genes vizinhos e do replicão |
| `results/genbank/genpept_features.csv` | Regiões e sítios dos registos GenPept |
| `results/blast/blast_all_hits.csv` | Todos os hits de todas as pesquisas BLAST |
| `results/blast/blast_homologs.csv` | Homólogos que cumprem os critérios |
| `results/blast/blast_decision_summary.csv` | Resumo da decisão por base de dados |
| `results/blast/identity_vs_coverage.png` | Gráfico de identidade contra cobertura |
| `results/blast/blast_own_species_variants.csv` | Variantes da própria PETase e construções sintéticas |
| `results/blast/blast_variant_substitutions.csv` | Uma linha por substituição face à referência |
| `results/blast/blast_selected_homologs.csv` | Homólogos escolhidos para o alinhamento múltiplo |
| `results/blast/blast_homolog_structures.csv` | Estruturas do PDB de homólogos de outras espécies |
| `results/blast/triade_nos_hits.csv` | Aminoácidos da tríade e de outras oito posições em cada hit do BLAST |
| `results/blast/triade_resumo.csv` | Resumo por pesquisa, com os hits iguais e os cobertos em cada posição |
| `results/blast/triade_incompleta.csv` | Hits com a tríade incompleta e a sua descrição |
| `data/raw/uniprot/<acesso>.txt` | Registo UniProt da proteína |
| `data/raw/uniprot/pesquisa_WP_054022242.json` | Resposta da pesquisa no UniProt pelo acesso do NCBI |
| `data/raw/interpro/<acesso>.json` | Correspondências InterPro, da proteína e dos homólogos revistos |
| `data/raw/interpro/A0A0K8P6T7_previsoes_sequencia.json` | Previsões do Phobius e do TMbed publicadas pelo InterPro |
| `data/raw/pfam/PF12740.hmm.gz` | Modelo `PF12740` do Pfam |
| `data/raw/pfam/petase_e_homologos_revistos.faa` | Sequências dadas ao HMMER (PETase e homólogos revistos) |
| `data/raw/pdb/<PDB ID>.cif` | Estruturas experimentais usadas |
| `data/raw/pdb/AF-<acesso>.pdb` | Modelo predito do AlphaFold |
| `data/raw/pdb/AF-<acesso>.json` | Ficha do modelo do AlphaFold (versão e confiança global) |
| `data/raw/taxonomy_lineages.json` | Linhagens taxonómicas dos organismos da árvore |
| `data/processed/alignment/homologos_selecionados.faa` | Sequências completas dos homólogos escolhidos |
| `data/processed/alignment/entrada_mafft.faa` | Sequências dadas ao MAFFT (query + homólogos) |
| `data/processed/alignment/alinhamento_mafft.faa` | Alinhamento múltiplo (MAFFT L-INS-i), em FASTA |
| `data/processed/alignment/alinhamento_mafft.aln` | O mesmo alinhamento em Clustal (para Jalview/AliView) |
| `data/processed/alignment/alinhamento_mafft.phy` | O mesmo alinhamento completo em PHYLIP-relaxado |
| `data/processed/alignment/alinhamento_aparado.faa` | Alinhamento sem as colunas com mais de 50% de lacunas, usado na árvore |
| `data/processed/alignment/alinhamento_aparado.phy` | O alinhamento aparado em PHYLIP-relaxado (para IQ-TREE/RAxML-NG) |
| `data/processed/alignment/alinhamento_clustalo.faa` | Segundo alinhamento, feito com o Clustal Omega |
| `data/processed/iqtree/petase_ml.treefile` | Árvore de máxima verosimilhança, com SH-aLRT e UFBoot |
| `data/processed/iqtree/petase_ml.iqtree` | Relatório do IQ-TREE |
| `data/processed/iqtree/petase_ml.contree` | Árvore de consenso do IQ-TREE |
| `data/processed/hmmer/PF12740_hmmsearch.tbl` | Resultado do `hmmsearch` |
| `results/uniprot/uniprot_comments.csv` | Comentários funcionais e nível de evidência |
| `results/uniprot/uniprot_sites.csv` | Sítio ativo, ligação ao substrato, pontes dissulfureto, péptido sinal |
| `results/uniprot/uniprot_mutagenesis.csv` | Mutações com efeito medido na literatura |
| `results/uniprot/uniprot_crossrefs.csv` | Referências cruzadas do UniProt |
| `results/uniprot/variant_substitutions_vs_uniprot.csv` | Substituições do BLAST cruzadas com as mutações documentadas |
| `results/interpro/interpro_matches.csv` | Assinaturas e entradas InterPro da PETase |
| `results/interpro/interpro_architecture_homologs.csv` | Arquitetura de domínios dos homólogos revistos |
| `results/interpro/catalytic_residues_check.csv` | Verificação dos resíduos catalíticos nas regiões atribuídas |
| `results/interpro/pf12740_hmmer.csv` | E-values do `PF12740` no InterPro e recalculados com o HMMER |
| `results/structure/structures_examined.csv` | Estruturas examinadas, com mutações e ligandos |
| `results/structure/catalytic_triad_distances.csv` | Distâncias da tríade, no cristal e no modelo |
| `results/structure/disulfide_bonds.csv` | Distâncias S-S das pontes dissulfureto |
| `results/structure/binding_pocket_residues.csv` | Resíduos a menos de 5 Å do ligando |
| `results/structure/solvent_exposure.csv` | Exposição ao solvente do sítio ativo e da bolsa |
| `results/structure/alphafold_plddt.csv` | Confiança por resíduo do modelo AlphaFold |
| `results/structure/estrutura_plddt_e_bolsa.png` | Figura: confiança do modelo e proximidade ao nucleófilo |
| `results/structure/alphafold_resumo.csv` | Modelo do AlphaFold: versão, pLDDT global e RMSD com a 6EQE |
| `results/structure/sobreposicao_ligando.csv` | RMSD da sobreposição da 5XH3 à 6EQE, usada para colocar o ligando |
| `results/phylogeny/conservacao_por_posicao.csv` | Conservação de cada posição no alinhamento |
| `results/phylogeny/conservacao_alinhamento.png` | Figura: conservação com sítio ativo e bolsa marcados |
| `results/phylogeny/arvore_nj.newick` | Árvore NJ enraizada, com suporte de bootstrap |
| `results/phylogeny/arvore_nj.png` | Figura da árvore NJ |
| `results/phylogeny/arvore_ml.png` | Figura da árvore de máxima verosimilhança |
| `results/phylogeny/nj_vs_ml.csv` | Grupos da árvore NJ que existem na ML, com os suportes |
| `results/phylogeny/mafft_vs_clustalo_resumo.csv` | Colunas e colunas conservadas dos dois alinhamentos |
| `results/phylogeny/mafft_vs_clustalo_posicoes.csv` | Coluna de cada posição da PETase nos dois alinhamentos |
| `results/phylogeny/sequencias_alinhadas.csv` | Sequências usadas, com organismo, género e filo |
| `results/phylogeny/distancias_a_query.csv` | Distância de cada sequência à PETase |
| `results/phylogeny/concordancia_com_taxonomia.csv` | Concordância das árvores NJ e ML com a taxonomia |
| `results/phylogeny/conservacao_por_grupo.csv` | Conservação média do sítio ativo, da bolsa e das posições mutadas |
| `results/structure/estrutura_3d_sitio_ativo.png` | Figura 3D: esqueleto da proteína com a tríade, a bolsa, o ligando e as posições mutadas identificadas |
| `results/protein/protein_properties.csv` | Massa, ponto isoelétrico, GRAVY e cisteínas do precursor, do péptido sinal e da proteína madura |
| `results/protein/localizacao_prevista.csv` | Péptido sinal, regiões transmembranares e localização previstas |
| `data/processed/nucleotide/PETase_upstream.fna` | 300 pb antes do codão de iniciação (região promotora) |
| `results/regulation/reguladores_vizinhos.csv` | Reguladores transcricionais anotados perto do gene |
| `results/regulation/promotor_motivos.csv` | Ocorrências dos motivos -35, -10 e Shine-Dalgarno na região a montante |
| `results/regulation/promotor_esperado.csv` | Ocorrências encontradas e esperadas por acaso de cada motivo |
| `results/variants/variantes_natureza_vs_laboratorio.csv` | Posições de interesse: variação natural contra mutações de laboratório |
| `results/variants/variantes_naturais_homologos_proximos.csv` | Diferenças dos homólogos mais próximos nas posições de interesse |
| `results/linha_tabela_turma.csv` | Linha para a tabela partilhada da turma |
| `results/petase_tabela_turma.faa` | Sequência da proteína em FASTA, para partilhar com a turma |

## Pesquisas BLAST

Feitas a 27/12/2026 com `Blast.qblast` (blastp, BLASTP 2.18.0+), com a proteína `WP_054022242.1` (290 aa). Parâmetros iguais em todas: E-value máximo 1e-5, matriz BLOSUM62, abertura de lacuna 11, extensão 1 e sem filtro de baixa complexidade.

| Nome no notebook | Base de dados | Hits pedidos | Hits devolvidos | Ficheiro em `data/raw/blast/` |
|---|---|---|---|---|
| `swissprot` | swissprot | 100 | 12 | `PETase_blastp_swissprot_e1e-05_h100.xml` |
| `pdb` | pdb | 100 | 100 | `PETase_blastp_pdb_e1e-05_h100.xml` |
| `nr` | nr | 250 | 250 | `PETase_blastp_nr_e1e-05_h250.xml` |
| `nr_deep` | nr | 1000 | 1000 | `PETase_blastp_nr_e1e-05_h1000.xml` |

## Estado atual

Trabalho em curso. O código de todas as secções já foi simplificado. O notebook foi testado de cima a baixo em 30/12/2026, num ambiente novo criado a partir do `environment.yml`: uma vez com os ficheiros guardados em `data/` e outra só com os resultados do BLAST guardados. As pesquisas BLAST não foram repetidas.

## Limitações

- **4.7 e 4.11, género:** o "género" usado na contagem e na seleção é a primeira palavra do nome do organismo. Alguns nomes começam por uma família ou por outro grupo (por exemplo, `Burkholderiaceae bacterium`). O limite de 3 sequências aplica-se a essa palavra. Usar o género da taxonomia do NCBI mudaria algumas das 32 sequências selecionadas.
- **4.4, cobertura:** é calculada só com o primeiro HSP. Nestes resultados cada hit tem um único HSP; numa pesquisa nova pode não ser assim.

## Créditos

Análise da PETase realizada por Maria Nunes (PG63231).

### Uso de assistentes de IA

Usei o Claude (incluindo o Claude Code) e o ChatGPT como apoio ao longo do trabalho: na correção de
erros, na simplificação e melhoria do código, na escrita dos textos explicativos, na organização do
repositório e na verificação dos pontos pedidos no enunciado.

Parti de uma versão inicial minha, desenvolvida com apoio de IA. Na fase de simplificação, o código
e os textos foram revistos e em parte reescritos com o Claude Code, a meu pedido e com confirmação do que seria feito a cada passo. As afirmações biológicas
têm como fonte registos de bases de dados e artigos, e não os assistentes.

### Código de outros grupos

Até ao momento não foi usado.

### Bases de dados e programas

NCBI (GenBank, RefSeq, BLAST, Taxonomy), UniProt, InterPro, RCSB PDB, AlphaFold DB, Pfam, Biopython, pandas, matplotlib, MAFFT, Clustal Omega, IQ-TREE e HMMER.
