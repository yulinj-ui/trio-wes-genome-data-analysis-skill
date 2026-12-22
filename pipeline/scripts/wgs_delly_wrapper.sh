#!/usr/bin/env bash
# ============================================================================
# wgs_delly_wrapper.sh —— WGS Delly SV / CNV 封装（只产出未确认筛查候选）
#
# 必须 ASSAY=WGS。先读取 config，支持：
#   bash wgs_delly_wrapper.sh all|sr|cnv
#   CONFIG_FILE=/path/test_config.sh DRY_RUN=1 bash wgs_delly_wrapper.sh all
#
# Delly 2.6 的 SV 子命令是 `sr`（不是旧版的 `call`）；CNV 是 `cnv`。
# 输出：
#   $RESULTDIR/sv/delly/delly_sr.raw.bcf
#   $RESULTDIR/sv/delly/delly_sr.filtered.bcf
#   $RESULTDIR/sv/delly/delly_sr.vcf.gz
#   $RESULTDIR/sv/delly/cnv/<SID>.cnv.raw.bcf
#   $RESULTDIR/sv/delly/cnv/<SID>.cnv.filtered.bcf
#   $RESULTDIR/sv/delly/cnv/<SID>.cnv.vcf.gz
#   $RESULTDIR/sv/delly/wgs_delly_sv_candidates.tsv
#   $RESULTDIR/sv/delly/wgs_delly_cnv_candidates.tsv
#   $RESULTDIR/sv/delly/wgs_delly_summary.json
#   $RESULTDIR/sv/delly/gate/...
#
# 所有 CNV 候选保持 screen_positive_unconfirmed；随后由用户/报告确认正交验证，
# 不能凭 Delly 单独确诊。VCF/BCF 里的 sex chromosome 在 CNV 候选转换中跳过
#（默认 2n CNV 模型不适用于男性 X/Y；需另行性别感知分析），raw 结果仍保留。
# ============================================================================
set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${CONFIG_FILE:-$DIR/config.sh}"
[ -f "$CONFIG_FILE" ] || { echo "❌ [wgs-delly] 找不到 config: $CONFIG_FILE" >&2; exit 1; }
# shellcheck disable=SC1090
source "$CONFIG_FILE"

fail(){ echo "❌ [wgs-delly] $*" >&2; exit 1; }
MODE="${1:-all}"
case "$MODE" in all|sr|cnv) ;; *) fail "用法: $0 [all|sr|cnv]" ;; esac
DRY_RUN="${DRY_RUN:-0}"
[ "${ASSAY:-}" = "WGS" ] || fail "本封装仅用于 WGS（当前 ASSAY=${ASSAY:-<未设>}）；WES 禁止跑 Delly CNV。"

for var in CASE_ID FAMILY_MODE RESULTDIR WORKDIR REFDIR REF_FASTA; do
  eval "v=\${$var:-}"; [ -n "$v" ] || fail "$var 未设置。"
done
[ -f "$REF_FASTA" ] || fail "REF_FASTA 不存在: $REF_FASTA"
[ -d "$WORKDIR" ] || fail "WORKDIR 不存在: $WORKDIR"
# activate_env 来自 config（可提供 bcftools/python 环境）；测试配置可写 no-op。
activate_env

if [ -n "${DELLY_BIN:-}" ]; then
  [ -x "$DELLY_BIN" ] || fail "DELLY_BIN 不可执行: $DELLY_BIN"
elif [ -x "$HOME/miniforge3/envs/genome-sv-v2/bin/delly" ]; then
  DELLY_BIN="$HOME/miniforge3/envs/genome-sv-v2/bin/delly"
else
  DELLY_BIN="$(command -v delly || true)"
  [ -n "$DELLY_BIN" ] || fail "没有 delly；请设 DELLY_BIN 或激活 genome-sv-v2 环境。"
fi
command -v bcftools >/dev/null 2>&1 || fail "PATH 中没有 bcftools（config 的 activate_env 应提供）。"
command -v python3 >/dev/null 2>&1 || fail "PATH 中没有 python3。"

case "$FAMILY_MODE" in
  trio) EXP_N=3 ;; quad) EXP_N=4 ;; singleton) EXP_N=1 ;; *) fail "FAMILY_MODE 非法: $FAMILY_MODE" ;;
esac
SAMPLE_IDS=()
for sid in $(all_sample_ids); do SAMPLE_IDS+=("$sid"); done
[ "${#SAMPLE_IDS[@]}" = "$EXP_N" ] || fail "all_sample_ids 数量 ${#SAMPLE_IDS[@]} != $FAMILY_MODE 期望 $EXP_N"

CRAMS=()
for sid in "${SAMPLE_IDS[@]}"; do
  cram="$WORKDIR/$sid/$sid.final.cram"
  [ -f "$cram" ] || fail "找不到 WGS CRAM: ${cram}（请先完成 02_align.sh）"
  [ -f "$cram.crai" ] || fail "找不到 CRAM index: $cram.crai"
  CRAMS+=("$cram")
done

OUTDIR="$RESULTDIR/sv/delly"
CNVDIR="$OUTDIR/cnv"
mkdir -p "$OUTDIR" "$CNVDIR" "${LOGDIR:-$OUTDIR/logs}"
LOGFILE="${LOGDIR:-$OUTDIR/logs}/wgs_delly_${CASE_ID}.log"

run(){
  printf '[wgs-delly] ' >> "$LOGFILE"
  printf ' %q' "$@" >> "$LOGFILE"
  printf '\n' >> "$LOGFILE"
  if [ "$DRY_RUN" = "1" ]; then
    printf '[dry-run] '; printf ' %q' "$@"; printf '\n'
  else
    "$@"
  fi
}

declare -a CONV_ARGS=()
if [ "$MODE" = "all" ] || [ "$MODE" = "sr" ]; then
  SVRAW="$OUTDIR/delly_sr.raw.bcf"
  SVFILT="$OUTDIR/delly_sr.filtered.bcf"
  SVVCF="$OUTDIR/delly_sr.vcf.gz"
  # Delly 2.6: 用 `sr`；旧版文档的 `call` 在 2.6.0 不存在。
  if [ -n "${DELLY_EXCLUDE_BED:-}" ]; then
    [ -f "$DELLY_EXCLUDE_BED" ] || fail "DELLY_EXCLUDE_BED 不存在: $DELLY_EXCLUDE_BED"
    run "$DELLY_BIN" sr -g "$REF_FASTA" -h "${THREADS:-4}" -x "$DELLY_EXCLUDE_BED" \
      -o "$SVRAW" "${CRAMS[@]}"
  else
    run "$DELLY_BIN" sr -g "$REF_FASTA" -h "${THREADS:-4}" -o "$SVRAW" "${CRAMS[@]}"
  fi
  run "$DELLY_BIN" filter -f germline -p -o "$SVFILT" "$SVRAW"
  run bcftools view -Oz -o "$SVVCF" "$SVFILT"
  run bcftools index -ft "$SVVCF"
  CONV_ARGS+=(--input "delly_sr=$SVFILT")
fi

if [ "$MODE" = "all" ] || [ "$MODE" = "cnv" ]; then
  for sid in "${SAMPLE_IDS[@]}"; do
    cram="$WORKDIR/$sid/$sid.final.cram"
    raw="$CNVDIR/$sid.cnv.raw.bcf"
    filt="$CNVDIR/$sid.cnv.filtered.bcf"
    vcf="$CNVDIR/$sid.cnv.vcf.gz"
    # 默认 germline diploid；性别染色体需另行性别感知分析（见头注释）。
    if [ -n "${DELLY_EXCLUDE_BED:-}" ]; then
      run "$DELLY_BIN" cnv -g "$REF_FASTA" -m germline -x "$DELLY_EXCLUDE_BED" \
        -o "$raw" "$cram"
    else
      run "$DELLY_BIN" cnv -g "$REF_FASTA" -m germline -o "$raw" "$cram"
    fi
    run "$DELLY_BIN" filter -f germline -p -o "$filt" "$raw"
    run bcftools view -Oz -o "$vcf" "$filt"
    run bcftools index -ft "$vcf"
    CONV_ARGS+=(--input "delly_cnv=$filt")
  done
fi

if [ "$DRY_RUN" = "1" ]; then
  echo '[dry-run] 未实际运行 Delly；以上为将执行的命令。'
  exit 0
fi

if [ "$MODE" = "all" ] || [ "$MODE" = "sr" ]; then
  [ -s "$SVFILT" ] || fail "delly sr/filter 未生成非空 filtered BCF: $SVFILT"
fi
if [ "$MODE" = "all" ] || [ "$MODE" = "cnv" ]; then
  for sid in "${SAMPLE_IDS[@]}"; do
    [ -s "$CNVDIR/$sid.cnv.filtered.bcf" ] || fail "delly cnv 未生成非空 filtered BCF: $CNVDIR/$sid.cnv.filtered.bcf"
  done
fi

REFGENE="${GENE_ANNOTATION:-$REFDIR/../tools/annovar/humandb/hg38_refGeneWithVer.txt}"
if [ -f "$REFGENE" ]; then
  run python3 "$DIR/delly_to_cnv_candidates.py" --case-id "$CASE_ID" \
    --family-mode "$FAMILY_MODE" --refgene "$REFGENE" --outdir "$OUTDIR" "${CONV_ARGS[@]}"
else
  echo "⚠️ [wgs-delly] 未找到 refGene ($REFGENE)；genes 将写 UNANNOTATED。" >&2
  run python3 "$DIR/delly_to_cnv_candidates.py" --case-id "$CASE_ID" \
    --family-mode "$FAMILY_MODE" --outdir "$OUTDIR" "${CONV_ARGS[@]}"
fi

run python3 "$DIR/cnv_evidence_gate.py" \
  --input "$OUTDIR/wgs_delly_cnv_candidates.tsv" --outdir "$OUTDIR/gate"
echo "✅ [wgs-delly] 完成。所有 CNV 行仅为 screen_positive_unconfirmed；"
echo "   正式 CNV 评分必须另有正交确认（见 $OUTDIR/gate/）。"
