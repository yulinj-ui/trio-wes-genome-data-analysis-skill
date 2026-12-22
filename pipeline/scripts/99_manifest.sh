#!/usr/bin/env bash
# ============================================================================
# 99_manifest.sh —— 运行溯源清单(每病例跑完后生成)
# 记录:工具版本、参考构建+校验、样本→个体映射、QC汇总(覆盖度/somalier/MCC)、是否降级。
# 便于复现与实验室认可评审。产出 $RESULTDIR/manifest.json。
# ============================================================================
set -euo pipefail
DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; source "$DIR/config.sh"
activate_env
OUT="$RESULTDIR/manifest.json"
FM="${FAMILY_MODE:-trio}"
case "$FM" in
  trio)      VP=trio ;;
  quad)      VP=trio ;;
  singleton) VP=proband ;;
  *) echo "❌ FAMILY_MODE=$FM 非法（应为 trio / quad / singleton）" >&2; exit 1 ;;
esac
if [ -n "${VCF_PREFIX:-}" ] && [ "$VCF_PREFIX" != "$VP" ]; then
  echo "❌ FAMILY_MODE=$FM 要求 VCF_PREFIX=${VP}，当前 VCF_PREFIX=$VCF_PREFIX" >&2
  exit 1
fi
ANN="$RESULTDIR/${VP}.annot.vcf.gz"

# 清洗成单行、去引号/制表/回车,避免污染 JSON;$@ 允许传子命令(如 bwa-mem2 version)
ver(){ local v; v=$("$@" 2>&1 | head -1 | tr -d '"\t\r' | sed 's/[[:cntrl:]]//g; s/  */ /g' || true); echo "${v:-NA}"; }
gatk_ver=$(gatk --version 2>&1 | grep -i "Toolkit" | head -1 | tr -d '"\t\r' || echo NA)
snpeff_ver=$(snpEff -version 2>&1 | head -1 | tr -d '"\t\r' || echo NA)
# slivar 版本串里混着 git 报错("fatal: not a git repository")，只取 x.y.z 部分，别让垃圾进溯源文件
slivar_ver=$(slivar 2>&1 | grep -i version | head -1 | sed -n 's/.*version:[[:space:]]*\([0-9.]*\).*/\1/p' || true)
somalier_ver=$(somalier 2>&1 | grep -i version | head -1 | sed -n 's/.*version:[[:space:]]*\([0-9.]*\).*/\1/p' || true)
read_selfsm(){
  local v=""
  [ -f "$1" ] && v=$(awk 'NR==2{print $7}' "$1" 2>/dev/null || true)
  echo "${v:-NA}"
}
QC="$RESULTDIR/qc"
freemix="NA"; sibling_freemix=""
if [ "$FM" = "singleton" ]; then
  # 无父母对照，不能做母源污染评估，也不能把缺失说成“已评估为阴性”。
  mcc_status="not_applicable_singleton_no_parental_control"
  samples_json=$(printf '    "proband": "%s"' "$ID_FETUS")
elif [ "$FM" = "quad" ]; then
  freemix=$(read_selfsm "$QC/vbid_${ID_FETUS}.selfSM")
  sibling_freemix=$(read_selfsm "$QC/vbid_${ID_FETUS1}.selfSM")
  [ "$freemix" = "NA" ] && [ "$sibling_freemix" = "NA" ] && mcc_status="not_available" || mcc_status="from_verifybamid2"
  samples_json=$(printf '    "proband": "%s", "mother": "%s", "father": "%s", "sibling": "%s"' "$ID_FETUS" "$ID_MOTHER" "$ID_FATHER" "$ID_FETUS1")
else
  freemix=$(read_selfsm "$QC/verifybamid_fetus.selfSM")
  [ "$freemix" = "NA" ] && mcc_status="not_available" || mcc_status="from_verifybamid2"
  samples_json=$(printf '    "proband": "%s", "mother": "%s", "father": "%s"' "$ID_FETUS" "$ID_MOTHER" "$ID_FATHER")
fi
if [ "$FM" = "quad" ]; then
  sibling_qc=", \"sibling_FREEMIX\": \"$sibling_freemix\""
else
  sibling_qc=""
fi
# 先收完整 header，再用 shell pattern 判断。直接 `bcftools view -h | grep -q`
# 在 pipefail 下可能因 grep 提前退出、bcftools 收到 SIGPIPE 而误报 false。
ANN_HEADER=$(bcftools view -h "$ANN" 2>/dev/null || true)
dbnsfp_used=false
spliceai_used=false
case "$ANN_HEADER" in *"ID=REVEL_score"*) dbnsfp_used=true ;; esac
case "$ANN_HEADER" in *"ID=SpliceAI"*) spliceai_used=true ;; esac
nvar=$(bcftools view -H "$ANN" 2>/dev/null | wc -l | tr -d ' ')

cat > "$OUT" <<JSON
{
  "family_mode": "${FM}",
  "vcf_prefix": "${VP}",
  "assay": "${ASSAY:-NA}",
  "genome_build": "${GENOME_BUILD:-GRCh38}",
  "reference_fasta": "$REF_FASTA",
  "samples": {
${samples_json}
  },
  "tools": {
    "bwa_mem2": "$(ver bwa-mem2 version)", "samtools": "$(ver samtools --version)",
    "bcftools": "$(ver bcftools --version)", "gatk": "$gatk_ver", "snpeff": "$snpeff_ver",
    "slivar": "${slivar_ver:-NA}", "somalier": "${somalier_ver:-NA}",
    "verifybamid2": "present", "annovar_dbnsfp": "$DBNSFP_PROTOCOL"
  },
  "run_host": {
    "cpu_cores": ${HOST_NCPU:-0}, "mem_gb": ${HOST_MEM_GB:-0},
    "threads": ${THREADS:-0}, "java_heap_gb": ${MAXMEM_GB:-0}
  },
  "qc": {
    "fetus_FREEMIX": "$freemix", "MCC_THRESHOLD": "$MCC_THRESHOLD",
    "mcc_status": "$mcc_status"${sibling_qc}
  },
  "annotation": {
    "dbnsfp_used": $dbnsfp_used, "spliceai_used": $spliceai_used,
    "degraded_note": "$([ "$dbnsfp_used" = false ] && echo 'dbNSFP缺失: PP3/BP4不可用,判读强度下降' || echo '预测注释完整')"
  },
  "variant_count_annotated": $nvar,
  "generated_from": "trio-wes-genome-data-analysis-skill pipeline/scripts 00-07"
}
JSON
echo "[manifest] ✅ $OUT"
cat "$OUT"
