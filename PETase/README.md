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
│   │   ├── blast/                  resultados do BLAST (XML) e parâmetros (JSON)
│   │   ├── uniprot/  interpro/     registos do UniProt e do InterPro
│   │   ├── pdb/                    estruturas do PDB e modelo do AlphaFold
│   │   └── taxonomy_lineages.json  taxonomia dos organismos
│   └── processed/                  sequências e alinhamentos produzidos pelo notebook
└── results/                        tabelas (CSV), resumos (JSON) e figuras (PNG), por secção
```

## Ficheiros produzidos

| Ficheiro | Conteúdo |
|---|---|
| `data/raw/genbank/GCF_056715965.1_genomic.gb` | Montagem completa (cromossoma e plasmídeo) em formato GenBank |
| `data/raw/genbank/BBYR01000074.1_PETase_source.gb` | Contig da montagem antiga, de onde se recuperou o DNA original da PETase |
| `data/raw/genpept/<acesso>.gp` | Registos GenPept das versões da proteína |
| `data/raw/blast/PETase_blastp_<base>_e1e-05_h<n>.xml` | Resultado BLAST em XML (cache), uma pesquisa por ficheiro. |
| `data/raw/blast/PETase_blastp_<base>_e1e-05_h<n>.json` | Parâmetros e data de cada pesquisa |
| `data/processed/protein/PETase.faa` | Proteína de referência `WP_054022242.1` |
| `data/processed/nucleotide/PETase_GCF_056715965.1.fna` | DNA da PETase na montagem nova |
| `results/genbank/genbank_CDS.csv` | Tabela de todas as CDS da montagem |
| `results/genbank/petase_neighborhood.csv` | Genes vizinhos imediatos |
| `results/genbank/petase_window.csv` | Janela de genes à volta da PETase, com cadeia e distâncias |
| `results/genbank/petase_mobile_elements.csv` | Elementos associados a mobilidade no replicão |
| `results/genbank/petase_crossrefs.csv` | Referências cruzadas (`db_xref`) |
| `results/genbank/genpept_features.csv` | Regiões e sítios dos registos GenPept |
| `results/genbank/petase_qualifiers.json` | Todos os qualifiers da CDS da PETase |
| `results/genbank/genbank_summary.json` | Resumo da análise genómica |
| `results/blast/blast_all_hits.csv` | Todos os hits de todas as pesquisas BLAST |
| `results/blast/blast_homologs.csv` | Homólogos que cumprem os critérios |
| `results/blast/blast_decision_summary.csv` | Resumo da decisão por base de dados |
| `results/blast/identity_vs_coverage.png` | Gráfico de identidade contra cobertura |
| `results/blast/blast_own_species_variants.csv` | Variantes da própria PETase (PDB e sintéticas) |
| `results/blast/blast_variant_substitutions.csv` | Uma linha por substituição face à referência |
| `results/blast/blast_selected_homologs.csv` | Homólogos escolhidos para o alinhamento múltiplo |
| `results/blast/blast_homolog_structures.csv` | Estruturas do PDB de homólogos de outras espécies |
| `results/blast/blast_summary.json` | Parâmetros, critérios e contagens do BLAST |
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
| `results/structure/structure_summary.json` | Resumo da análise estrutural |
| `results/phylogeny/conservacao_por_posicao.csv` | Conservação de cada posição no alinhamento |
| `results/phylogeny/conservacao_alinhamento.png` | Figura: conservação com sítio ativo e bolsa marcados |
| `results/phylogeny/arvore_nj.newick` | Árvore NJ com suporte de bootstrap |
| `results/phylogeny/arvore_nj.png` | Figura da árvore |
| `results/phylogeny/sequencias_alinhadas.csv` | Sequências usadas, com organismo, género e filo |
| `results/phylogeny/distancias_a_query.csv` | Distância de cada sequência à PETase |
| `results/phylogeny/concordancia_com_taxonomia.csv` | Concordância entre a árvore e a taxonomia |
| `results/phylogeny/phylogeny_summary.json` | Resumo do alinhamento e da filogenia |
| `results/structure/estrutura_3d_sitio_ativo.png` | Figura 3D: esqueleto da proteína com a tríade, a bolsa e as posições mutadas identificadas |
| `results/protein/protein_properties.csv` | Massa, ponto isoelétrico, GRAVY e cisteínas do precursor, do péptido sinal e da proteína madura |
| `data/processed/nucleotide/PETase_upstream.fna` | 300 pb antes do codão de iniciação (região promotora) |
| `results/regulation/reguladores_vizinhos.csv` | Reguladores transcricionais anotados perto do gene |
| `results/regulation/promotor_motivos.csv` | Ocorrências dos motivos -35, -10 e Shine-Dalgarno na região a montante |
| `results/regulation/promotor_candidatos.csv` | Pares -35/-10 com espaçamento compatível com um promotor |
| `results/regulation/regulation_summary.json` | Resumo da análise de regulação |
| `results/variants/variantes_natureza_vs_laboratorio.csv` | Posições de interesse: variação natural contra mutações de laboratório |
| `results/variants/variantes_naturais_homologos_proximos.csv` | Diferenças dos homólogos mais próximos nas posições de interesse |
| `results/linha_tabela_turma.csv` | Linha para a tabela partilhada da turma |

## Estado atual

Trabalho em curso. O notebook foi testado de cima a baixo em 29/12/2026, num ambiente criado a partir do `environment.yml`, com os ficheiros guardados em `data/`. As pesquisas BLAST não foram repetidas nesse teste.

Por resolver:

- **6.5, 7.10, 8.5 e 8.9:** falta o texto que explica a célula.

## Limitações

- **4.8 e 4.12, género:** o "género" usado na contagem e na seleção é a primeira palavra do nome do organismo. Alguns nomes começam por uma família ou por outro grupo (por exemplo, `Burkholderiaceae bacterium`). O limite de 3 sequências aplica-se a essa palavra. Usar o género da taxonomia do NCBI mudaria algumas das 32 sequências selecionadas.
- **8.6, bootstrap:** as réplicas não têm semente fixa, por isso os valores de suporte variam se a árvore for refeita. Com a árvore guardada em `results/phylogeny/arvore_nj.newick`, os valores mantêm-se.

## Créditos

Análise da PETase realizada por Maria Nunes (PG63231).

### Uso de assistentes de IA

Ferramentas: Claude (incluindo Claude Code) e ChatGPT.

| Parte | Utilização |
|---|---|
| Secções 1 a 8 | Base do código feita por mim; correção de erros e melhoramento com apoio de IA. |
| Secções 9 a 12 | Maior utilização de IA na escrita do código. |
| Textos explicativos | Escritos com apoio de IA. |
| Organização da pasta, README e revisão do notebook | Feitas com apoio de IA. |
| Correções de 29/12/2026: código | Escritas pelo Claude Code, a meu pedido: respostas guardadas em ficheiro (5.1 e 7.7), indicação do E-value 0 (6.2 e 12), identificação do mutante e do ligando (7.5), etiquetas da figura 3D (7.9), exportação PHYLIP (8.3 e 8.9), taxonomia (8.7), figura da árvore (8.8), reação na tabela da turma (12), caminhos relativos em todo o notebook e remoção das conclusões escritas pelos `print` (2.5, 7.7, 8.7 e 10.2). |
| Correções de 29/12/2026: textos | O Claude Code reescreveu ou encurtou textos explicativos das secções 1 a 8, 10 e 11. |
| Correções de 29/12/2026: testes | O Claude Code criou o ambiente, correu o notebook, comparou os resultados e recalculou o E-value do `PF12740` com o HMMER (`pyhmmer`), fora do notebook. |

### Código de outros grupos

Até ao momento não foi usado.

### Bases de dados e programas

NCBI (GenBank, RefSeq, BLAST, Taxonomy), UniProt, InterPro, RCSB PDB, AlphaFold DB, Biopython, pandas, matplotlib e MAFFT.
