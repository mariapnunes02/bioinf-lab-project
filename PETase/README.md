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
4. Homologia com BLAST (`swissprot`, `pdb` e `nr`)
5. Registo UniProt
6. Domínios e famílias (InterPro)
7. Estrutura (PDB e AlphaFold)
8. Alinhamento múltiplo (MAFFT) e filogenia (Neighbor-Joining)
9. Propriedades da proteína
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

O `environment.yml` já instala o MAFFT. Em alternativa, `pip install -r requirements.txt` instala só os pacotes de Python; nesse caso o notebook usa o alinhamento guardado em `data/`.

Os resultados demorados, como o BLAST, estão guardados em `data/` e o notebook carrega-os. Com esses ficheiros presentes, o notebook corre sem internet. Para repetir uma consulta, apaga-se o ficheiro correspondente e corre-se de novo, com ligação à internet.

## Estrutura de pastas

```text
PETase/
├── PETase_analise_completa.ipynb   notebook com código, resultados e explicações
├── environment.yml                 ambiente conda (inclui o MAFFT)
├── requirements.txt                só os pacotes de Python
├── data/
│   ├── raw/                        dados tal como vêm das bases de dados
│   │   ├── genbank/  genpept/      registos do NCBI
│   │   ├── blast/                  resultados do BLAST (XML)
│   │   ├── uniprot/  interpro/     registos do UniProt e do InterPro
│   │   ├── pdb/                    estruturas do PDB e modelo do AlphaFold
│   │   └── taxonomy_lineages.json  taxonomia dos organismos
│   └── processed/                  sequências e alinhamentos produzidos pelo notebook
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
| `data/raw/uniprot/<acesso>.txt` | Registo UniProt da proteína |
| `data/raw/uniprot/pesquisa_WP_054022242.json` | Resposta da pesquisa no UniProt pelo acesso do NCBI |
| `data/raw/interpro/<acesso>.json` | Correspondências InterPro, da proteína e dos homólogos revistos |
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
| `results/uniprot/uniprot_comments.csv` | Comentários funcionais e nível de evidência |
| `results/uniprot/uniprot_sites.csv` | Sítio ativo, ligação ao substrato, pontes dissulfureto, péptido sinal |
| `results/uniprot/uniprot_mutagenesis.csv` | Mutações com efeito medido na literatura |
| `results/uniprot/uniprot_crossrefs.csv` | Referências cruzadas do UniProt |
| `results/uniprot/variant_substitutions_vs_uniprot.csv` | Substituições do BLAST cruzadas com as mutações documentadas |
| `results/interpro/interpro_matches.csv` | Assinaturas e entradas InterPro da PETase |
| `results/interpro/interpro_architecture_homologs.csv` | Arquitetura de domínios dos homólogos revistos |
| `results/interpro/catalytic_residues_check.csv` | Verificação dos resíduos catalíticos nas regiões atribuídas |
| `results/structure/structures_examined.csv` | Estruturas examinadas, com mutações e ligandos |
| `results/structure/catalytic_triad_distances.csv` | Distâncias da tríade, no cristal e no modelo |
| `results/structure/disulfide_bonds.csv` | Distâncias S-S das pontes dissulfureto |
| `results/structure/binding_pocket_residues.csv` | Resíduos a menos de 5 Å do ligando |
| `results/structure/solvent_exposure.csv` | Exposição ao solvente do sítio ativo e da bolsa |
| `results/structure/alphafold_plddt.csv` | Confiança por resíduo do modelo AlphaFold |
| `results/structure/estrutura_plddt_e_bolsa.png` | Figura: confiança do modelo e proximidade ao nucleófilo |
| `results/structure/alphafold_resumo.csv` | Modelo do AlphaFold: versão, pLDDT global e RMSD com a 6EQE |
| `results/phylogeny/conservacao_por_posicao.csv` | Conservação de cada posição no alinhamento |
| `results/phylogeny/conservacao_alinhamento.png` | Figura: conservação com sítio ativo e bolsa marcados |
| `results/phylogeny/arvore_nj.newick` | Árvore NJ enraizada, com suporte de bootstrap |
| `results/phylogeny/arvore_nj.png` | Figura da árvore |
| `results/phylogeny/sequencias_alinhadas.csv` | Sequências usadas, com organismo, género e filo |
| `results/phylogeny/distancias_a_query.csv` | Distância de cada sequência à PETase |
| `results/phylogeny/concordancia_com_taxonomia.csv` | Concordância entre a árvore e a taxonomia |
| `results/phylogeny/conservacao_por_grupo.csv` | Conservação média do sítio ativo, da bolsa e das posições mutadas |
| `results/structure/estrutura_3d_sitio_ativo.png` | Figura 3D: esqueleto da proteína com a tríade, a bolsa e as posições mutadas identificadas |
| `results/protein/protein_properties.csv` | Massa, ponto isoelétrico, GRAVY e cisteínas do precursor, do péptido sinal e da proteína madura |
| `data/processed/nucleotide/PETase_upstream.fna` | 300 pb antes do codão de iniciação (região promotora) |
| `results/regulation/reguladores_vizinhos.csv` | Reguladores transcricionais anotados perto do gene |
| `results/regulation/promotor_motivos.csv` | Ocorrências dos motivos -35, -10 e Shine-Dalgarno na região a montante |
| `results/variants/variantes_natureza_vs_laboratorio.csv` | Posições de interesse: variação natural contra mutações de laboratório |
| `results/variants/variantes_naturais_homologos_proximos.csv` | Diferenças dos homólogos mais próximos nas posições de interesse |
| `results/linha_tabela_turma.csv` | Linha para a tabela partilhada da turma |

## Pesquisas BLAST

Feitas a 27/12/2026 com `Blast.qblast` (blastp, BLASTP 2.18.0+), com a proteína `WP_054022242.1` (290 aa). Parâmetros iguais em todas: E-value máximo 1e-5, matriz BLOSUM62, abertura de lacuna 11, extensão 1 e sem filtro de baixa complexidade.

| Nome no notebook | Base de dados | Hits pedidos | Hits devolvidos | Ficheiro em `data/raw/blast/` |
|---|---|---|---|---|
| `swissprot` | swissprot | 100 | 12 | `PETase_blastp_swissprot_e1e-05_h100.xml` |
| `pdb` | pdb | 100 | 100 | `PETase_blastp_pdb_e1e-05_h100.xml` |
| `nr` | nr | 250 | 250 | `PETase_blastp_nr_e1e-05_h250.xml` |
| `nr_deep` | nr | 1000 | 1000 | `PETase_blastp_nr_e1e-05_h1000.xml` |

## Estado atual

Trabalho em curso. O código de todas as secções já foi simplificado. O notebook foi testado de cima a baixo em 29/12/2026, num ambiente novo criado a partir do `environment.yml`: uma vez com os ficheiros guardados em `data/` e outra só com os resultados do BLAST guardados. As pesquisas BLAST não foram repetidas.

## Limitações

- **4.7 e 4.11, género:** o "género" usado na contagem e na seleção é a primeira palavra do nome do organismo. Alguns nomes começam por uma família ou por outro grupo (por exemplo, `Burkholderiaceae bacterium`). O limite de 3 sequências aplica-se a essa palavra. Usar o género da taxonomia do NCBI mudaria algumas das 32 sequências selecionadas.
- **4.4, cobertura:** é calculada só com o primeiro HSP. Nestes resultados cada hit tem um único HSP; numa pesquisa nova pode não ser assim.

## Créditos

Análise da PETase realizada por Maria Nunes (PG63231).

### Uso de assistentes de IA

Ferramentas: Claude (incluindo Claude Code) e ChatGPT.

| Parte | Utilização |
|---|---|
| Secções 1 a 8 | A versão anterior tinha a base do código feita por mim, com correções e melhoramentos com apoio de IA. O código e os textos atuais foram reescritos pelo Claude Code na simplificação, a partir dessa versão. |
| Secções 9 a 12 | A versão anterior já tinha maior utilização de IA na escrita do código e dos textos. O código e os textos atuais foram reescritos pelo Claude Code na simplificação. |
| Organização da pasta, README e revisão do notebook | Feitas com apoio de IA. |
| Correções de 29/12/2026: código | Escritas pelo Claude Code, a meu pedido: respostas guardadas em ficheiro (5.1 e 7.7), indicação do E-value 0 (6.2 e 12), identificação do mutante e do ligando (7.3), etiquetas da figura 3D (7.9), exportação PHYLIP (8.3), taxonomia (8.7), figura da árvore (8.8), reação na tabela da turma (12), caminhos relativos em todo o notebook e remoção das conclusões escritas pelos `print` (2.3, 7.7, 8.7 e 10.2). |
| Correções de 29/12/2026: variantes | O Claude Code detetou que a entrada sintética `WOR09925` não era comparável com a PETase. Os critérios (85% de identidade em 4.10 e 7 entradas em 7.5) foram propostos por assistentes de IA (Claude Code e Claude) e aprovados por mim. O código foi escrito pelo Claude Code. |
| Correções de 29/12/2026: 8CRU e ligandos | A exclusão da `8CRU` (7.2 e 4.10), a indicação do p-nitrofenol da `5XH2` (7.2) e a razão para usar a `5XH3` (7.3) foram propostas por assistentes de IA (Claude Code e Claude) e aprovadas por mim. O código e os textos foram escritos pelo Claude Code. |
| Correções de 29/12/2026: suportes da árvore | O erro na contagem e no desenho dos suportes de bootstrap (8.6 e 8.8) foi detetado pelo Claude Code. A correção (enraizar todas as árvores antes de contar) foi proposta pelo Claude e aprovada por mim. O código foi escrito pelo Claude Code. |
| Correções de 29/12/2026: textos | O Claude Code reescreveu ou encurtou textos explicativos das secções 1 a 8, 10 e 11. |
| Texto de 8.5 (figura da conservação) | Escrito pelo Claude e aprovado por mim. |
| Correções de 29/12/2026: testes | O Claude Code criou o ambiente, correu o notebook, comparou os resultados e recalculou o E-value do `PF12740` com o HMMER (`pyhmmer`), fora do notebook. |

### Código de outros grupos

Até ao momento não foi usado.

### Bases de dados e programas

NCBI (GenBank, RefSeq, BLAST, Taxonomy), UniProt, InterPro, RCSB PDB, AlphaFold DB, Biopython, pandas, matplotlib e MAFFT.
