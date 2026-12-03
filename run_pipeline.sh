#!/usr/bin/env bash
set -euo pipefail

# Параметры пайплайна
SAMPLES="samples.csv"
N_READS=8000000
THREADS=2
REL=48
IDX_DIR="salmon_idx_pc"

mkdir -p raw trim qc salmon multiqc

# 1. Сборка индекса белок-кодирующих транскриптов GENCODE v48
if [ ! -d "${IDX_DIR}" ]; then
  FASTA="gencode.v${REL}.pc_transcripts.fa.gz"
  wget -q "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${REL}/${FASTA}"
  salmon index -t "${FASTA}" -i "${IDX_DIR}" -p "${THREADS}"
fi

# 2. Скачивание прочтений, тримминг и квантификация экспрессии
for r in $(cut -d, -f1 "${SAMPLES}" | tail -n +2); do
  if [ -f "salmon/${r}/quant.sf" ]; then
    echo "[SKIP] ${r} уже обработан"
    continue
  fi

  echo "[RUN] Обработка образца ${r}"
  fastq-dump "${r}" -X "${N_READS}" --split-3 --gzip -O raw/

  fastp -i "raw/${r}_1.fastq.gz" -I "raw/${r}_2.fastq.gz"         -o "trim/${r}_1.fq.gz" -O "trim/${r}_2.fq.gz"         --detect_adapter_for_pe -w "${THREADS}"         -h "qc/${r}.fastp.html" -j "qc/${r}.fastp.json"

  salmon quant -i "${IDX_DIR}" -l A                -1 "trim/${r}_1.fq.gz" -2 "trim/${r}_2.fq.gz"                --validateMappings --seqBias --gcBias                -p "${THREADS}" -o "salmon/${r}"

  rm -f "raw/${r}"* "trim/${r}"*
done

# 3. Сводный отчёт контроля качества
multiqc qc salmon -o multiqc
