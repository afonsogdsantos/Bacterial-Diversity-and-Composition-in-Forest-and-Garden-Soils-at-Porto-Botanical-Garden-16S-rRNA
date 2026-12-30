# Diversidade e composição das comunidades bacterianas em solos de floresta e jardim do Jardim Botânico do Porto por sequenciação do gene 16S rRNA

**Sequenciação de Genomas e Metagenómica · Trabalho Prático 2**  
Licenciatura em Bioinformática · 3.º ano · 1.º semestre · Faculdade de Ciências da Universidade do Porto  
**Autores** — Afonso Santos e Rafael Santos

**[Como executar a análise](#como-executar)** · [Artigo completo (PDF)](SGM_TP2_Afonso_Santos_Rafael_Santos.pdf)

## Introdução e objetivos

Este trabalho compara a diversidade e a composição das comunidades bacterianas de solos de floresta e de jardim do Jardim Botânico do Porto. A partir dos dados de sequenciação do gene 16S rRNA das campanhas de 2025 e 2026, avaliámos se os solos do mesmo ambiente apresentam comunidades mais semelhantes entre si.

A análise em Python parte das contagens por género e tem três objetivos específicos:

- Comparar a riqueza, a equitabilidade e a composição bacteriana entre os dois ambientes.
- Avaliar se os perfis observados em 2026 se aproximam dos locais de referência de 2025.
- Determinar até que ponto a profundidade de sequenciação e a filtragem de géneros raros alteram as conclusões.

## Estrutura do repositório

| Ficheiro ou pasta | Conteúdo |
| --- | --- |
| [analise.py](analise.py) | Código da análise e geração das figuras |
| [abundancias.tsv](abundancias.tsv) | Contagens por género e por biblioteca |
| [locais.tsv](locais.tsv) | Coordenadas dos locais de amostragem por campanha |
| [requirements.txt](requirements.txt) | Versões de NumPy, SciPy, scikit-learn e Matplotlib |
| [resultados/](resultados/) | Figuras em PNG, tabelas em TSV e resumo em texto |
| [Artigo em PDF](SGM_TP2_Afonso_Santos_Rafael_Santos.pdf) | Relatório final com as tabelas suplementares |

## Dados e métodos

Usámos a [tabela de abundâncias da unidade curricular](https://github.com/pascoalf/SGM_26/blob/59a27f09735d9819b3630248a9b7a4c29933da07/epi2me_results/abundance_table_genus_25_26.tsv) da versão `59a27f0`. Os dados necessários já estão incluídos no repositório. A análise começa após a classificação taxonómica e não requer ficheiros FASTQ.

Na análise principal, excluímos as [bibliotecas assinaladas por baixa qualidade](https://github.com/pascoalf/SGM_26/blob/59a27f09735d9819b3630248a9b7a4c29933da07/exclusoes_qc.R), as leituras sem classificação e os géneros representados por uma única leitura em cada biblioteca. Analisámos a comunidade simulada M1 separadamente.

Nas preparações de 20 ng de 2026, os barcodes 07 e 08 correspondem, respetivamente, à SJ5 e à SF4, conforme a correção comunicada pela docente. O barcode 07 foi excluído pelo controlo de qualidade. Para a SF4, comparámos os barcodes 03 (10 ng) e 08 (20 ng).

| Análise | Métodos | Resultados |
| --- | --- | --- |
| Diversidade alfa | Riqueza, Shannon e equitabilidade de Pielou | [Métricas por biblioteca](resultados/alpha_min2.tsv) |
| Diversidade beta | Bray–Curtis, Jaccard e ordenação nMDS | [Comparações entre pares](resultados/pares_min2.tsv) |
| Comparação entre ambientes | Permutação exata dos seis locais de 2025 | [Partições](resultados/particoes.tsv) |
| Composição taxonómica | Abundâncias relativas por biblioteca | [Filos](resultados/filo.tsv) e [géneros](resultados/genero.tsv) |
| Sensibilidade | Rarefação, três limiares de abundância e omissão de bibliotecas | [Riqueza por preparação](resultados/riqueza_pares.tsv) e [omissões](resultados/omissoes.tsv) |

## Tabelas suplementares

- **S1** · [Géneros dominantes](resultados/dominantes.tsv). Os cinco géneros foram selecionados pela abundância relativa média nas 11 bibliotecas, com o mínimo de duas leituras por género e por biblioteca. Para cada limiar (1, 2 ou 3 leituras), comparámos os três locais de floresta (F) e os três de jardim (J) de 2025, dando o mesmo peso a cada local. As médias e os extremos estão em percentagem. A diferença F − J está em pontos percentuais.
- **S2** · [Omissão de bibliotecas](resultados/omissoes.tsv). Cada linha indica os totais após retirar uma biblioteca de 2026. A primeira linha inclui todas as bibliotecas.
- **S3** · [Partições](resultados/particoes.tsv). A linha `SF1+SF2+SF3` de cada métrica e limiar corresponde à divisão observada. O contraste é a média das nove dissimilaridades entre ambientes menos a média dos seis pares do mesmo ambiente. Os valores por par estão disponíveis para os mínimos de [uma](resultados/pares_min1.tsv), [duas](resultados/pares_min2.tsv) e [três leituras](resultados/pares_min3.tsv).

A [classificação dos géneros](resultados/classificacao_generos.tsv) recalcula a ordem de abundância média nas 11 bibliotecas para cada limiar. Permite verificar a entrada de *Usitatibacter* entre os cinco primeiros com o mínimo de três leituras. A seleção da tabela S1 permanece fixa para comparar os mesmos géneros.

## Como executar

Usa **Python 3.12** em Ubuntu ou WSL. No GitHub, seleciona **Code → Download ZIP**, extrai o ficheiro e abre o terminal na pasta que contém `analise.py`.

### Primeira execução

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python analise.py
```

### Execuções seguintes

```bash
.venv/bin/python analise.py
```

O programa grava as tabelas e as dez figuras em [resultados/](resultados/). Cada execução substitui os ficheiros com o mesmo nome.

## Resumo dos resultados

Nas duas campanhas, identificámos 372 géneros bacterianos. Em 2025, os solos de floresta e de jardim apresentaram valores médios de diversidade de Shannon semelhantes, mas a composição bacteriana variou mais entre os locais de jardim. A riqueza observada foi sensível à profundidade de sequenciação e à inclusão de géneros raros.
