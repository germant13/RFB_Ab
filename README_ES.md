# Guía rápida en español

Este repositorio fusiona los cuatro paquetes desarrollados para el análisis de correlación entre ST, alelos de ABUW0143, alelos de FhuE y perfiles combinados. La guía completa y los comandos detallados están en `README.md`.

## Decisión sobre entornos

Se utilizan tres entornos, no uno:

1. `rif_assoc_analysis`: todos los análisis estadísticos, figuras y pasos de cierre livianos.
2. `rif_phylogenomics`: Snippy, Gubbins, MAFFT, trimAl, IQ-TREE y PHIPack.
3. `rif_synteny`: Prokka, BLAST y Clinker.

Esto evita forzar dependencias incompatibles de Gubbins y las herramientas de anotación dentro del entorno estadístico. El paquete correcto para el visualizador Clinker es `clinker-py`, aunque el comando que se ejecuta es `clinker`.

## Instalación principal

```bash
mamba env create -f envs/environment_analysis.yml
conda activate rif_assoc_analysis
bash workflow/check_installation.sh analysis
```

## Configuración

1. Colocar o referenciar los `.clstr` y la tabla MLST en `config/association.yaml`.
2. Revisar los umbrales en `config/extended.yaml`.
3. Colocar las rutas de genomas, referencia, proteínas y queries en `config/closure.yaml`.

## Flujo estadístico completo

```bash
conda activate rif_assoc_analysis
bash workflow/run_all_lightweight.sh   config/association.yaml   config/extended.yaml   config/closure.yaml   9999
```

También se puede correr cada etapa por separado:

```bash
bash workflow/run_01_association.sh config/association.yaml 9999
bash workflow/run_02_extended.sh results extended_association_results config/extended.yaml
bash workflow/run_03_improved_plots.sh results improved_plots
bash workflow/run_04_lightweight_closure.sh config/closure.yaml closure_results
```

Antes de interpretar, revisar siempre:

```text
results/03_QC/genomes_with_missing_data.tsv
results/03_QC/dataset_summary.tsv
```

## Filogenómica

```bash
mamba env create -f envs/environment_phylogenomics.yml
conda activate rif_phylogenomics
bash workflow/check_installation.sh phylogenomics
bash workflow/run_phylogenomics_after_subset.sh config/closure.yaml closure_results
bash workflow/run_gene_trees_after_subset.sh config/closure.yaml closure_results
```

## Syntenia

```bash
mamba env create -f envs/environment_synteny.yml
conda activate rif_synteny
bash workflow/check_installation.sh synteny
bash workflow/run_synteny_after_selection.sh config/closure.yaml closure_results
```

## Verificación rápida

```bash
conda activate rif_assoc_analysis
bash tests/smoke_test.sh
```

El test rápido valida todo el nivel Python con datos de ejemplo. Los módulos pesados requieren los entornos externos y datos biológicos reales.

## GitHub

```bash
git init
git add .
git commit -m "Initial integrated ST-allele association pipeline"
git branch -M main
git remote add origin <URL_DEL_REPOSITORIO>
git push -u origin main
```

Antes de hacerlo público, revisar `CITATION.cff`, completar colaboradores y agregar una licencia explícita.
