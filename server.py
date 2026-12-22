#!/usr/bin/env python3
"""
CNV / VUS Non-AI Rule-Based Clinical Information Helper (MVP)
Zero AI / LLM calls — 100% deterministic rule matching over official public datasets:
  - Local SQLite: ClinGen Gene & Region Dosage Sensitivity (CC0), GenCC (CC0 1.0)
  - Cached live REST: Ensembl Overlap API (gene/exon coordinates), NCBI ClinVar E-utilities
  - Deep links: ClinGen, ClinVar, DECIPHER, OMIM, DGV, gnomAD-SV, UCSC
"""

import datetime
import json
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import threading
import time
import urllib.parse
import urllib.request
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
BUNDLED_DB_PATH = os.path.join(BASE_DIR, "data", "cnv.db")
DATA_DIR = os.path.abspath(os.environ.get("DATA_DIR") or os.path.join(BASE_DIR, "data"))
DB_PATH = os.path.join(DATA_DIR, "cnv.db")
STATIC_DIR = os.path.join(BASE_DIR, "static")
SYNC_SCRIPT = os.path.join(BASE_DIR, "scripts", "sync_data.py")

SYNC_STATE = {"running": False, "last_run_utc": None, "last_error": None}
SYNC_LOCK = threading.Lock()

# Chromosome max lengths (GRCh37 & GRCh38) for strict coordinate validation
CHR_LENGTHS = {
    "GRCh37": {
        "1": 249250621, "2": 243199373, "3": 198022430, "4": 191154276, "5": 180915260,
        "6": 171115067, "7": 159138663, "8": 146364022, "9": 141213431, "10": 135534747,
        "11": 135006516, "12": 133851895, "13": 115169878, "14": 107349540, "15": 102531392,
        "16": 90354753, "17": 81195210, "18": 78077248, "19": 59128983, "20": 63025520,
        "21": 48129895, "22": 51304566, "X": 155270560, "Y": 59373566,
    },
    "GRCh38": {
        "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555, "5": 181538259,
        "6": 170805979, "7": 159345973, "8": 145138636, "9": 138394717, "10": 133797422,
        "11": 135086622, "12": 133275309, "13": 114364328, "14": 107043718, "15": 101991189,
        "16": 90338345, "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
        "21": 46709983, "22": 50818468, "X": 156040895, "Y": 57227415,
    },
}

# Categorical priority for ClinGen Dosage Sensitivity (NOT numeric max!)
CLINGEN_PRIORITY = {
    "3": 100,
    "2": 80,
    "1": 60,
    "30": 40,
    "0": 20,
    "40": 10,
    "Not Yet Evaluated": 5,
    "Awaiting Review": 5,
}

CLINGEN_LABELS = {
    "3": ("3 分（明确敏感）", "有充分临床证据表明该基因/区域剂量改变可致病"),
    "2": ("2 分（新兴证据）", "有初步新兴证据提示可能敏感，尚未达到充分级别"),
    "1": ("1 分（少量证据）", "仅有极少病例提示，证据尚不充分"),
    "30": ("30（常染色体隐性相关）", "与常染色体隐性遗传（AR）表型相关，单拷贝杂合通常不直接按显性剂量致病"),
    "0": ("0 分（无可用证据）", "目前没有证据表明剂量敏感（注意：不等于“已证实良性”）"),
    "40": ("40（不太可能敏感）", "已有证据提示该基因/区域不太可能对剂量改变敏感"),
    "Not Yet Evaluated": ("待评估（未完成官方评审）", "ClinGen 尚未完成正式人工评审，既不是已证实敏感，也不是已证实良性"),
    "Awaiting Review": ("待审（Awaiting Review）", "已列入队列等待 ClinGen 专家组评审，暂无官方结论"),
}

GENCC_PRIORITY = {
    "Definitive": 100,
    "Strong": 85,
    "Moderate": 70,
    "Supportive": 55,
    "Limited": 40,
    "Disputed Evidence": 20,
    "Refuted Evidence": 10,
    "No Known Disease Relationship": 5,
}

GENCC_ZH = {
    "Definitive": "明确（Definitive）",
    "Strong": "强证据（Strong）",
    "Moderate": "中等证据（Moderate）",
    "Supportive": "支持性（Supportive）",
    "Limited": "证据有限（Limited）",
    "Disputed Evidence": "存在争议（Disputed）",
    "Refuted Evidence": "已反驳（Refuted）",
    "No Known Disease Relationship": "无已知疾病关联",
}

MOI_NORMALIZE = {
    "Autosomal recessive": ("AR", "常染色体隐性（AR）"),
    "Autosomal dominant": ("AD", "常染色体显性（AD）"),
    "X-linked recessive": ("XLR", "X 连锁隐性（XLR）"),
    "X-linked dominant": ("XLD", "X 连锁显性（XLD）"),
    "X-linked": ("XL", "X 连锁（XL）"),
    "Semidominant": ("SD", "半显性（Semidominant）"),
    "Mitochondrial": ("MT", "线粒体遗传"),
}


def get_db():
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    return conn


def get_metadata():
    conn = get_db()
    rows = conn.execute("SELECT key, value FROM metadata").fetchall()
    conn.close()
    return {r["key"]: r["value"] for r in rows}


def cache_get(key: str):
    conn = get_db()
    row = conn.execute("SELECT payload FROM api_cache WHERE cache_key = ?", (key,)).fetchone()
    conn.close()
    if row:
        return json.loads(row["payload"])
    return None


def cache_set(key: str, payload):
    conn = get_db()
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    conn.execute(
        "INSERT OR REPLACE INTO api_cache(cache_key, payload, created_at) VALUES (?, ?, ?)",
        (key, json.dumps(payload, ensure_ascii=False), now),
    )
    conn.commit()
    conn.close()


def _clean_coord(num_str: str) -> int:
    return int(re.sub(r"[\s,，]", "", num_str))


def parse_report_text(text: str):
    """Parse common Chinese/English CMA & CNV-seq report notations deterministically."""
    raw = text.strip()
    result = {"raw": raw, "build": None, "chrom": None, "start": None, "end": None, "type": None, "notes": []}

    # Genome build detection (only when explicitly stated; never guessed!)
    if re.search(r"(?<![A-Za-z0-9])(GRCh37|hg19)(?![A-Za-z0-9])", raw, re.IGNORECASE):
        result["build"] = "GRCh37"
    elif re.search(r"(?<![A-Za-z0-9])(GRCh38|hg38)(?![A-Za-z0-9])", raw, re.IGNORECASE):
        result["build"] = "GRCh38"

    # CNV type detection (supports x1/x3, Unicode ×1/×3, del(9)/dup(9), HGVS ...del/...dup, Chinese)
    if re.search(r"([x×]\s*[34]\b|\bdup\b|\d+dup\b|\)dup\b|duplication|gain|重复|拷贝数增加)", raw, re.IGNORECASE):
        result["type"] = "DUP"
    elif re.search(r"([x×]\s*[01]\b|\bdel\b|\d+del\b|\)del\b|deletion|loss|缺失|拷贝数减少)", raw, re.IGNORECASE):
        result["type"] = "DEL"

    # Pattern 1: ISCN array notation e.g. arr[GRCh37] 1p36.31p36.23(5588468_ 8898638)x1 or 22q11.21(18 648 855_21 800 471)×1
    m = re.search(
        r"(?<![0-9A-Za-z.])([0-9]{1,2}|X|Y)[pq][0-9.]+(?:[-–~]?[pq][0-9.]+)?\s*[（(]\s*([0-9][0-9,\s]*[0-9])\s*[-–~_]\s*([0-9][0-9,\s]*[0-9])\s*[）)]",
        raw,
        re.IGNORECASE,
    )
    if m:
        result["chrom"] = m.group(1).upper()
        result["start"] = _clean_coord(m.group(2))
        result["end"] = _clean_coord(m.group(3))
        return result

    # Pattern 2a: RefSeq HGVS e.g. NC_000009.11:g.28664150_28789849del
    m = re.search(
        r"\bNC_0000([0-2][0-9])(?:\.[0-9]+)?\s*[:：]\s*(?:g\.?\s*[（(]?)?\s*([0-9][0-9,\s]*[0-9])\s*[-–~_]\s*([0-9][0-9,\s]*[0-9])",
        raw,
        re.IGNORECASE,
    )
    if m:
        cnum = int(m.group(1))
        if 1 <= cnum <= 22:
            result["chrom"] = str(cnum)
        elif cnum == 23:
            result["chrom"] = "X"
        elif cnum == 24:
            result["chrom"] = "Y"
        if result["chrom"]:
            result["start"] = _clean_coord(m.group(2))
            result["end"] = _clean_coord(m.group(3))
            return result

    # Pattern 2b: HGVS / CNV-seq / genomic notation
    # e.g. chr9:g.28664150_28789849del, chr22：g(18 880 000_21 480 000)dup, chr5:94580000-95060000
    m = re.search(
        r"(?<![0-9A-Za-z.])(?:chr)?([0-9]{1,2}|X|Y)\s*[:：]\s*(?:g\.?\s*[（(]?)?\s*([0-9][0-9,\s]*[0-9])\s*[-–~_]\s*([0-9][0-9,\s]*[0-9])",
        raw,
        re.IGNORECASE,
    )
    if m:
        result["chrom"] = m.group(1).upper()
        result["start"] = _clean_coord(m.group(2))
        result["end"] = _clean_coord(m.group(3))
        return result

    return result


def fetch_ensembl_genes(build: str, chrom: str, start: int, end: int):
    cache_key = f"ensembl_genes:{build}:{chrom}:{start}-{end}"
    cached = cache_get(cache_key)
    if cached is not None:
        return cached, True

    span = end - start + 1
    if span > 50_000_000:
        return {"error": "片段长度超过 50 Mb（超大染色体片段），请结合核型分析并分段查询"}, False

    host = "https://grch37.rest.ensembl.org" if build == "GRCh37" else "https://rest.ensembl.org"
    chunk_size = 4_500_000  # Ensembl REST hard limit is 5,000,000 bp per request
    merged = []
    seen_ids = set()
    cur = start
    try:
        while cur <= end:
            seg_end = min(end, cur + chunk_size - 1)
            url = f"{host}/overlap/region/human/{chrom}:{cur}-{seg_end}?feature=gene"
            req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "cnv-vus-helper/0.2"})
            with urllib.request.urlopen(req, timeout=20) as resp:
                chunk_data = json.loads(resp.read().decode("utf-8"))
            for item in chunk_data:
                gid = item.get("id")
                if gid and gid not in seen_ids:
                    seen_ids.add(gid)
                    merged.append(item)
            cur = seg_end + 1
        cache_set(cache_key, merged)
        return merged, False
    except Exception as e:
        return {"error": str(e)}, False

def fetch_clinvar_summary(build: str, chrom: str, start: int, end: int, cnv_type: str):
    """Query NCBI ClinVar E-utilities for overlapping same-direction CNVs (cached)."""
    cache_key = f"clinvar_v2:{build}:{chrom}:{start}-{end}:{cnv_type}"
    cached = cache_get(cache_key)
    if cached is not None:
        return cached

    pos_field = "chrpos37" if build == "GRCh37" else "chrpos38"
    type_filter = (
        '("copy number gain"[Type] OR "duplication"[Type])'
        if cnv_type == "DUP"
        else '("copy number loss"[Type] OR "deletion"[Type])'
    )
    term = f"{chrom}[chr] AND {start}:{end}[{pos_field}] AND {type_filter}"
    params = urllib.parse.urlencode({"db": "clinvar", "term": term, "retmode": "json", "retmax": "40"})
    esearch_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?{params}"

    summary = {
        "status": "ok",
        "total_region_hits": 0,
        "sampled_count": 0,
        "matched_cnv_count": 0,
        "counts": {
            "Pathogenic": 0,
            "Likely pathogenic": 0,
            "Uncertain significance": 0,
            "Likely benign": 0,
            "Benign": 0,
            "Other/Conflicting": 0,
        },
        "examples": [],
        "note": "仅统计 ClinVar 中与该区间重叠且方向一致（同为缺失或同为重复）的 CNV 条目（最多抽样前 40 条）；条数不代表独立患者人数，亦未做严格互惠重叠率过滤，请点击外链核查具体范围。",
    }
    try:
        req = urllib.request.Request(esearch_url, headers={"User-Agent": "cnv-vus-helper/0.1"})
        with urllib.request.urlopen(req, timeout=15) as resp:
            es_data = json.loads(resp.read().decode("utf-8"))
        id_list = es_data.get("esearchresult", {}).get("idlist", [])
        summary["total_region_hits"] = int(es_data.get("esearchresult", {}).get("count", 0))
        summary["sampled_count"] = len(id_list[:40])
        if not id_list:
            cache_set(cache_key, summary)
            return summary
        sum_params = urllib.parse.urlencode({"db": "clinvar", "id": ",".join(id_list[:40]), "retmode": "json"})
        esum_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?{sum_params}"
        req2 = urllib.request.Request(esum_url, headers={"User-Agent": "cnv-vus-helper/0.1"})
        with urllib.request.urlopen(req2, timeout=20) as resp2:
            sum_data = json.loads(resp2.read().decode("utf-8")).get("result", {})

        target_words = ("duplication", "gain", "dup") if cnv_type == "DUP" else ("deletion", "loss", "del")
        for uid in id_list[:40]:
            item = sum_data.get(str(uid))
            if not isinstance(item, dict):
                continue
            obj_type = (item.get("obj_type") or "").lower()
            title = item.get("title") or ""
            # Filter to structural / copy-number variants of matching direction
            if not any(w in obj_type or w in title.lower() for w in ("copy number", "duplication", "deletion", "gain", "loss")):
                continue
            if not any(w in obj_type or w in title.lower() for w in target_words):
                continue

            germline = item.get("germline_classification") or item.get("clinical_significance") or {}
            desc = (germline.get("description") or "").strip()
            review = (germline.get("review_status") or "").strip()
            d_low = desc.lower()
            if "conflicting" in d_low:
                bucket = "Other/Conflicting"
            elif "likely pathogenic" in d_low:
                bucket = "Likely pathogenic"
            elif "pathogenic" in d_low:
                bucket = "Pathogenic"
            elif "uncertain" in d_low:
                bucket = "Uncertain significance"
            elif "likely benign" in d_low:
                bucket = "Likely benign"
            elif "benign" in d_low:
                bucket = "Benign"
            else:
                bucket = "Other/Conflicting"

            summary["matched_cnv_count"] += 1
            summary["counts"][bucket] += 1
            if len(summary["examples"]) < 6:
                summary["examples"].append(
                    {
                        "uid": str(uid),
                        "title": title[:140],
                        "significance": desc or "未注明",
                        "review_status": review,
                        "url": f"https://www.ncbi.nlm.nih.gov/clinvar/variation/{uid}/",
                    }
                )
        cache_set(cache_key, summary)
        return summary
    except Exception as e:
        summary["status"] = "unavailable"
        summary["error"] = str(e)
        return summary


def fetch_gnomad_sv(build: str, chrom: str, start: int, end: int, cnv_type: str):
    """Query gnomAD-SV GraphQL API (v2.1 for GRCh37, v4.1 for GRCh38) with local SQLite cache."""
    dataset = "gnomad_sv_r2_1" if build == "GRCh37" else "gnomad_sv_r4"
    dataset_label = "gnomAD-SV v2.1 (GRCh37)" if build == "GRCh37" else "gnomAD-SV v4.1 (GRCh38)"
    cache_key = f"gnomad_sv:{build}:{chrom}:{start}:{end}:{cnv_type}"
    cached = cache_get(cache_key)
    if cached is not None:
        return cached

    result = {
        "status": "ok",
        "dataset": dataset,
        "dataset_label": dataset_label,
        "total_region_svs": 0,
        "same_dir_count": 0,
        "high_overlap_count": 0,
        "high_overlap_max_af": None,
        "any_same_dir_max_af": None,
        "mcnv_count": 0,
        "common_1pct_hit": False,
        "variants": [],
        "error": None,
    }

    query_len = max(1, end - start + 1)
    # gnomAD GraphQL rejects very large regions (>2.5Mb in some releases); clamp/report gracefully
    if query_len > 10_000_000:
        result["status"] = "region_too_large"
        result["error"] = "查询片段超过 10 Mb，gnomAD 实时区间接口不支持超大片段，请点击下方 gnomAD-SV 外链分段查看。"
        return result

    gql = {
        "query": (
            f'{{ region(chrom: "{chrom}", start: {start}, stop: {end}, reference_genome: {build}) {{ '
            f"structural_variants(dataset: {dataset}) {{ "
            "variant_id type pos end length af ac an homozygote_count filters "
            "} } }"
        )
    }
    try:
        req = urllib.request.Request(
            "https://gnomad.broadinstitute.org/api",
            data=json.dumps(gql).encode("utf-8"),
            headers={
                "Content-Type": "application/json",
                "User-Agent": "cnv-vus-helper/0.2 (non-AI clinical reference)",
            },
        )
        with urllib.request.urlopen(req, timeout=18) as resp:
            body = json.loads(resp.read().decode("utf-8"))
        if body.get("errors"):
            result["status"] = "unavailable"
            result["error"] = body["errors"][0].get("message", "gnomAD API error")
            return result

        svs = (((body.get("data") or {}).get("region") or {}).get("structural_variants")) or []
        result["total_region_svs"] = len(svs)

        matched = []
        for sv in svs:
            sv_type = (sv.get("type") or "").upper()
            if sv_type == "MCNV":
                result["mcnv_count"] += 1
                continue
            if sv_type != cnv_type:
                continue

            sv_pos = int(sv.get("pos") or 0)
            sv_end = int(sv.get("end") or 0)
            if sv_end < sv_pos:
                sv_pos, sv_end = sv_end, sv_pos
            ov_bp = max(0, min(end, sv_end) - max(start, sv_pos) + 1)
            if ov_bp <= 0:
                continue

            sv_len = max(1, sv_end - sv_pos + 1)
            query_cov = round(ov_bp * 100.0 / query_len, 1)
            sv_cov = round(ov_bp * 100.0 / sv_len, 1)
            recip_ov = round(min(query_cov, sv_cov), 1)

            af = sv.get("af")
            af_val = float(af) if af is not None else 0.0
            ac = int(sv.get("ac") or 0)
            an = int(sv.get("an") or 0)
            hom = int(sv.get("homozygote_count") or 0)
            filters = sv.get("filters") or []
            is_pass = len(filters) == 0 or filters == ["PASS"]
            vid = sv.get("variant_id") or ""

            result["same_dir_count"] += 1
            if result["any_same_dir_max_af"] is None or af_val > result["any_same_dir_max_af"]:
                result["any_same_dir_max_af"] = af_val

            if recip_ov >= 50.0:
                result["high_overlap_count"] += 1
                if result["high_overlap_max_af"] is None or af_val > result["high_overlap_max_af"]:
                    result["high_overlap_max_af"] = af_val
                if is_pass and af_val >= 0.01 and an >= 1000:
                    result["common_1pct_hit"] = True

            matched.append(
                {
                    "variant_id": vid,
                    "type": sv_type,
                    "pos": sv_pos,
                    "end": sv_end,
                    "length_kb": round(sv_len / 1000.0, 2),
                    "query_cov_pct": query_cov,
                    "sv_cov_pct": sv_cov,
                    "reciprocal_overlap_pct": recip_ov,
                    "af": af_val,
                    "af_pct": round(af_val * 100.0, 4),
                    "ac": ac,
                    "an": an,
                    "homozygote_count": hom,
                    "is_pass": is_pass,
                    "filters": filters,
                    "url": f"https://gnomad.broadinstitute.org/variant/{urllib.parse.quote(vid)}?dataset={dataset}",
                }
            )

        matched.sort(key=lambda x: (-x["reciprocal_overlap_pct"], -x["af"]))
        result["variants"] = matched[:10]
        cache_set(cache_key, result)
        return result
    except Exception as e:
        result["status"] = "unavailable"
        result["error"] = str(e)
        return result


def lookup_disease_zh(conn: sqlite3.Connection, disease_curie: str):
    """Map MONDO:xxxxxxx or ORPHA:xxxx to Orphanet Chinese disease name (no AI)."""
    if not disease_curie:
        return None
    curie = disease_curie.strip()
    try:
        if curie.upper().startswith("ORPHA:") or curie.upper().startswith("ORPHANET:"):
            code = curie.split(":", 1)[1].strip()
            row = conn.execute("SELECT name_zh FROM orphanet_zh WHERE orpha_code = ? LIMIT 1", (code,)).fetchone()
            return row["name_zh"] if row else None
        if curie.upper().startswith("MONDO:"):
            row = conn.execute(
                """
                SELECT z.name_zh
                FROM mondo_orpha_map m
                JOIN orphanet_zh z ON z.orpha_code = m.orpha_code
                WHERE m.mondo_id = ?
                LIMIT 1
                """,
                (curie,),
            ).fetchone()
            return row["name_zh"] if row else None
    except sqlite3.OperationalError:
        return None
    return None


def lookup_gene_orphanet_zh(conn: sqlite3.Connection, symbol: str):
    """Fetch Orphanet Chinese disease names directly linked to a gene symbol (fallback/supplement)."""
    try:
        rows = conn.execute(
            """
            SELECT g.orpha_code, g.name_en, z.name_zh
            FROM orphanet_gene_disease g
            JOIN orphanet_zh z ON z.orpha_code = g.orpha_code
            WHERE g.gene_symbol = ?
            LIMIT 5
            """,
            (symbol,),
        ).fetchall()
        return [{"orpha_code": r["orpha_code"], "name_zh": r["name_zh"], "name_en": r["name_en"]} for r in rows]
    except sqlite3.OperationalError:
        return []


def normalize_moi(moi_raw: str):
    if not moi_raw or "unknown" in moi_raw.lower():
        return "UNKNOWN", "未注明"
    for k, v in MOI_NORMALIZE.items():
        if k.lower() in moi_raw.lower():
            return v
    return "OTHER", moi_raw


def classify_clingen_score(score: str):
    s = (score or "").strip()
    if not s:
        return "Not Yet Evaluated", CLINGEN_LABELS["Not Yet Evaluated"][0], CLINGEN_LABELS["Not Yet Evaluated"][1]
    if s in CLINGEN_LABELS:
        return s, CLINGEN_LABELS[s][0], CLINGEN_LABELS[s][1]
    return s, s, "ClinGen 原始分类代码"


def build_deep_links(build: str, chrom: str, start: int, end: int, cnv_type: str):
    ucsc_db = "hg19" if build == "GRCh37" else "hg38"
    pos_field = "chrpos37" if build == "GRCh37" else "chrpos38"
    clinvar_q = urllib.parse.quote(f"{chrom}[chr] AND {start}:{end}[{pos_field}]")
    gnomad_ds = "gnomad_sv_r2_1" if build == "GRCh37" else "gnomad_sv_r4"
    return [
        {
            "name": "ClinVar（美国临床变异库）",
            "url": f"https://www.ncbi.nlm.nih.gov/clinvar/?term={clinvar_q}",
            "desc": "查全球实验室提交的同类缺失/重复案例与致病性分类",
        },
        {
            "name": "ClinGen 剂量敏感性官网",
            "url": f"https://search.clinicalgenome.org/kb/gene-dosage/region/{chrom}:{start}-{end}",
            "desc": "查权威专家组对单倍剂量不足（HI）和三倍剂量敏感（TS）的正式评审",
        },
        {
            "name": "DECIPHER（英国患者基因组库）",
            "url": f"https://www.deciphergenomics.org/browser#q/{chrom}:{start}-{end}",
            "desc": "查患者级 CNV 记录与表型（因版权条款，请直接跳转官网浏览）",
        },
        {
            "name": "DGV（正常人群良性变异库）",
            "url": f"https://dgv.tcag.ca/gb2/gbrowse/dgv2_{ucsc_db}/?name=chr{chrom}:{start}-{end}",
            "desc": "查健康对照人群中是否常见相同片段的变异",
        },
        {
            "name": "gnomAD-SV（大规模人群结构变异库）",
            "url": f"https://gnomad.broadinstitute.org/region/{chrom}-{start}-{end}?dataset={gnomad_ds}",
            "desc": "查一般人群中的结构变异等位基因频率",
        },
        {
            "name": "UCSC 基因组浏览器",
            "url": f"https://genome.ucsc.edu/cgi-bin/hgTracks?db={ucsc_db}&position=chr{chrom}:{start}-{end}",
            "desc": "可视化查看该区段上的外显子、基因与保守区域",
        },
        {
            "name": "ClinGen 官方 CNV 算分器",
            "url": "https://cnvcalc.clinicalgenome.org/cnvcalc/",
            "desc": "ACMG/ClinGen 2020 官方交互式人工算分表（供遗传咨询医生核对）",
        },
    ]


def analyze_cnv(payload: dict):
    if not isinstance(payload, dict):
        return {"error": "请求体必须为 JSON 对象。"}, 400
    build = str(payload.get("build") or "").strip()
    if build not in ("GRCh37", "GRCh38"):
        return {"error": "请明确选择基因组版本（GRCh37/hg19 或 GRCh38/hg38），系统绝不会盲猜坐标版本。"}, 400

    chrom = str(payload.get("chrom") or "").strip().upper().replace("CHR", "")
    if chrom not in CHR_LENGTHS[build]:
        return {"error": f"无效的染色体编号：{chrom}（支持 1-22、X、Y）"}, 400

    try:
        start = int(str(payload.get("start")).replace(",", "").strip())
        end = int(str(payload.get("end")).replace(",", "").strip())
    except Exception:
        return {"error": "起止坐标必须为正整数。"}, 400

    if start <= 0 or end <= 0 or start >= end:
        return {"error": "起始坐标必须大于 0 且小于终止坐标。"}, 400

    max_len = CHR_LENGTHS[build][chrom]
    if end > max_len:
        return {"error": f"终止坐标 {end:,} 超过 {build} 的 chr{chrom} 最大长度（{max_len:,}），请核对基因组版本是否选错！"}, 400

    cnv_type = str(payload.get("type") or "").strip().upper()
    if cnv_type not in ("DEL", "DUP"):
        return {"error": "变异类型必须为 DEL（缺失）或 DUP（重复）。"}, 400

    try:
        del_ref_kb = float(payload.get("del_threshold_kb", 500))
        dup_ref_kb = float(payload.get("dup_threshold_kb", 1000))
        if not (0 < del_ref_kb < 1e9 and 0 < dup_ref_kb < 1e9):
            raise ValueError("out of range")
    except Exception:
        return {"error": "长度参考阈值必须为有效正数。"}, 400
    length_bp = end - start + 1
    length_kb = round(length_bp / 1000.0, 2)
    length_mb = round(length_bp / 1_000_000.0, 3)

    # 1. Fetch overlapping genes from Ensembl (cached)
    ens_raw, ens_from_cache = fetch_ensembl_genes(build, chrom, start, end)
    if isinstance(ens_raw, dict) and "error" in ens_raw:
        return {"error": f"Ensembl 基因区间查询失败：{ens_raw['error']}"}, 502

    conn = get_db()

    # 2. Check ClinGen Region Curation overlap (separate syndrome regions HI/TS in 1/2/3 from benign population regions 40)
    dir_key = "hi_score" if cnv_type == "DEL" else "ts_score"
    reg_rows = conn.execute(
        """
        SELECT * FROM clingen_regions
        WHERE build = ? AND chrom = ? AND start_pos <= ? AND end_pos >= ?
        """,
        (build, chrom, end, start),
    ).fetchall()

    syndrome_regions = []
    benign_regions = []
    for r in reg_rows:
        r_start, r_end = r["start_pos"], r["end_pos"]
        ov_bp = max(0, min(end, r_end) - max(start, r_start) + 1)
        reg_len = max(1, r_end - r_start + 1)
        pct_of_region = round(ov_bp * 100.0 / reg_len, 1)
        complete_inclusion = start <= r_start and end >= r_end
        hi_code, hi_label, hi_desc = classify_clingen_score(r["hi_score"])
        ts_code, ts_label, ts_desc = classify_clingen_score(r["ts_score"])
        rel_reg_score = hi_code if cnv_type == "DEL" else ts_code
        reg_item = {
            "isca_id": r["isca_id"],
            "region_name": r["region_name"],
            "cytoband": r["cytoband"],
            "location": f"chr{r['chrom']}:{r_start:,}-{r_end:,}",
            "pct_of_region": pct_of_region,
            "complete_inclusion": complete_inclusion,
            "hi_score": hi_code,
            "hi_label": hi_label,
            "ts_score": ts_code,
            "ts_label": ts_label,
            "date_evaluated": r["date_evaluated"],
            "url": f"https://search.clinicalgenome.org/kb/gene-dosage/region/{r['isca_id']}",
        }
        if rel_reg_score in ("1", "2", "3"):
            reg_item["category"] = "syndrome"
            syndrome_regions.append(reg_item)
        elif rel_reg_score == "40":
            reg_item["category"] = "benign_population"
            benign_regions.append(reg_item)
    matched_regions = syndrome_regions

    # 3. Annotate each unique gene with ClinGen Gene Dosage + GenCC Validity & MOI
    protein_coding_genes = []
    non_coding_genes = []
    seen_gene_ids = set()

    for g in ens_raw:
        gid = g.get("id") or ""
        if gid in seen_gene_ids:
            continue
        seen_gene_ids.add(gid)

        symbol = (g.get("external_name") or gid).strip()
        biotype = (g.get("biotype") or "unknown").strip()
        g_start = int(g.get("start") or 0)
        g_end = int(g.get("end") or 0)
        g_len = max(1, g_end - g_start + 1)
        ov_bp = max(0, min(end, g_end) - max(start, g_start) + 1)
        ov_pct = round(ov_bp * 100.0 / g_len, 1)

        if start <= g_start and end >= g_end:
            cov_type = "whole_gene"
            cov_label = "完整包含整基因"
        elif start > g_start and end < g_end:
            cov_type = "intragenic"
            cov_label = "位于基因内部（两端点均在基因内）"
        else:
            cov_type = "partial_overlap"
            cov_label = "部分覆盖（有断点落在基因内）"

        if biotype != "protein_coding":
            non_coding_genes.append({"symbol": symbol, "id": gid, "biotype": biotype, "coverage_label": cov_label})
            continue

        # Lookup ClinGen Gene Curation
        cg = conn.execute(
            "SELECT * FROM clingen_genes WHERE build = ? AND gene_symbol = ? LIMIT 1",
            (build, symbol),
        ).fetchone()

        if cg:
            hi_code, hi_label, hi_desc = classify_clingen_score(cg["hi_score"])
            ts_code, ts_label, ts_desc = classify_clingen_score(cg["ts_score"])
            cg_date = cg["date_evaluated"] or ""
            cg_cyto = cg["cytoband"] or ""
        else:
            hi_code, hi_label, hi_desc = "Not Yet Evaluated", "未收录（ClinGen 暂未评审）", "未在 ClinGen 剂量敏感性基因库中完成评审"
            ts_code, ts_label, ts_desc = "Not Yet Evaluated", "未收录（ClinGen 暂未评审）", "未在 ClinGen 剂量敏感性基因库中完成评审"
            cg_date = ""
            cg_cyto = ""

        # Lookup GenCC Assertions
        gencc_rows = conn.execute(
            "SELECT * FROM gencc_assertions WHERE gene_symbol = ?",
            (symbol,),
        ).fetchall()

        diseases_map = {}
        moi_codes = set()
        strong_moi_codes = set()
        weak_moi_codes = set()
        moi_labels = []
        best_validity = None
        best_validity_rank = -1
        has_conflict = False
        validity_set = set()

        for gr in gencc_rows:
            cls = gr["classification_title"]
            rank = GENCC_PRIORITY.get(cls, 0)
            validity_set.add(cls)
            if rank > best_validity_rank:
                best_validity_rank = rank
                best_validity = cls
            m_code, m_label = normalize_moi(gr["moi_title"])
            if m_code != "UNKNOWN":
                if m_code not in moi_codes:
                    moi_codes.add(m_code)
                    moi_labels.append(m_label)
                if cls in ("Definitive", "Strong", "Moderate"):
                    strong_moi_codes.add(m_code)
                else:
                    weak_moi_codes.add(m_code)
            d_key = gr["disease_curie"] or gr["disease_title"]
            if d_key not in diseases_map or rank > GENCC_PRIORITY.get(diseases_map[d_key]["classification"], 0):
                zh_name = lookup_disease_zh(conn, gr["disease_curie"])
                diseases_map[d_key] = {
                    "disease_curie": gr["disease_curie"],
                    "disease_title": gr["disease_title"],
                    "disease_title_zh": zh_name,
                    "classification": cls,
                    "classification_zh": GENCC_ZH.get(cls, cls),
                    "moi_code": m_code,
                    "moi_label": m_label,
                    "submitter": gr["submitter_title"],
                }

        if len(validity_set) > 1 and any(v in ("Definitive", "Strong", "Moderate") for v in validity_set) and any(
            v in ("Limited", "Disputed Evidence", "Refuted Evidence") for v in validity_set
        ):
            has_conflict = True

        # Relevant dosage score for this CNV direction
        rel_code = hi_code if cnv_type == "DEL" else ts_code
        rel_label = hi_label if cnv_type == "DEL" else ts_label

        protein_coding_genes.append(
            {
                "symbol": symbol,
                "ensembl_id": gid,
                "location": f"chr{chrom}:{g_start:,}-{g_end:,}",
                "cytoband": cg_cyto,
                "coverage_type": cov_type,
                "coverage_label": cov_label,
                "overlap_pct": ov_pct,
                "hi_score": hi_code,
                "hi_label": hi_label,
                "hi_desc": hi_desc,
                "ts_score": ts_code,
                "ts_label": ts_label,
                "ts_desc": ts_desc,
                "relevant_dosage_score": rel_code,
                "relevant_dosage_label": rel_label,
                "clingen_date": cg_date,
                "gencc_best_validity": best_validity or "Not Evaluated",
                "gencc_best_validity_zh": GENCC_ZH.get(best_validity, "GenCC 暂无收录") if best_validity else "GenCC 暂无收录",
                "gencc_has_conflict": has_conflict,
                "moi_codes": sorted(moi_codes),
                "strong_moi_codes": sorted(strong_moi_codes),
                "weak_moi_codes": sorted(weak_moi_codes),
                "moi_labels": moi_labels if moi_labels else ["暂无明确遗传方式记录"],
                "diseases": sorted(diseases_map.values(), key=lambda x: -GENCC_PRIORITY.get(x["classification"], 0))[:5],
                "orphanet_zh_diseases": lookup_gene_orphanet_zh(conn, symbol),
                "links": {
                    "clingen": f"https://search.clinicalgenome.org/kb/gene-dosage/{symbol}",
                    "omim": f"https://www.omim.org/search?search={urllib.parse.quote(symbol)}",
                    "gencc": f"https://search.thegencc.org/genes/{urllib.parse.quote(symbol)}",
                },
            }
        )

    conn.close()

    # Sort genes: highest clinical relevance first
    protein_coding_genes.sort(
        key=lambda x: (
            -CLINGEN_PRIORITY.get(x["relevant_dosage_score"], 0),
            -GENCC_PRIORITY.get(x["gencc_best_validity"], 0),
            x["symbol"],
        )
    )

    # 4. ClinVar live overlap summary
    clinvar = fetch_clinvar_summary(build, chrom, start, end, cnv_type)
    gnomad_sv = fetch_gnomad_sv(build, chrom, start, end, cnv_type)

    # 5. Deterministic ACMG/ClinGen 2020 Automated Subset Calculation (Riggs et al. 2020)
    pc_count = len(protein_coding_genes)
    acmg_rules = []
    auto_score = 0.0

    # Section 1: Initial Assessment of Genomic Content
    if pc_count > 0:
        acmg_rules.append(
            {
                "code": "1A",
                "name": "包含蛋白编码基因或其他已知功能元件",
                "status": "met",
                "points": 0.0,
                "detail": f"共覆盖 {pc_count} 个蛋白编码基因（另含 {len(non_coding_genes)} 个非编码/假基因），继续后续评估。",
            }
        )
    else:
        auto_score += -0.60
        acmg_rules.append(
            {
                "code": "1B",
                "name": "不包含蛋白编码基因",
                "status": "conditional",
                "points": -0.60,
                "detail": "区间内未检出蛋白编码基因（按指南暂计 -0.60，仍需医生核查是否涉及已知非编码调控元件）。",
            }
        )

    # Section 2: Overlap with Established HI/TS Genes or Regions
    dir_name = "单倍剂量不足（HI=3）" if cnv_type == "DEL" else "三倍剂量敏感（TS=3）"
    complete_3_genes = [g["symbol"] for g in protein_coding_genes if g[dir_key] == "3" and g["coverage_type"] == "whole_gene"]
    complete_3_regions = [r["region_name"] for r in matched_regions if r[dir_key] == "3" and r["complete_inclusion"]]
    partial_3_genes = [g["symbol"] for g in protein_coding_genes if g[dir_key] == "3" and g["coverage_type"] != "whole_gene"]
    partial_3_regions = [r["region_name"] for r in matched_regions if r[dir_key] == "3" and not r["complete_inclusion"]]

    if complete_3_genes or complete_3_regions:
        auto_score += 1.00
        hits = complete_3_genes + complete_3_regions
        acmg_rules.append(
            {
                "code": "2A",
                "name": f"完整包含已证实的 {dir_name} 基因或关键区域",
                "status": "met",
                "points": 1.00,
                "detail": f"命中：{', '.join(hits[:5])}",
            }
        )
    elif partial_3_genes or partial_3_regions:
        hits = partial_3_genes + partial_3_regions
        acmg_rules.append(
            {
                "code": "2B/2C/2D/2E",
                "name": f"部分重叠 {dir_name} 基因或关键区域",
                "status": "needs_review",
                "points": None,
                "detail": f"部分重叠：{', '.join(hits[:5])}；需结合外显子/断点与 PVS1 规则由医生人工评估，系统不自动继承 +1.00。",
            }
        )
    else:
        acmg_rules.append(
            {
                "code": "2A",
                "name": f"完整包含已证实的 {dir_name} 基因或关键区域",
                "status": "not_met",
                "points": 0.0,
                "detail": f"未命中任何 ClinGen {dir_name} 基因或已知关键区域（未触发）。",
            }
        )

    # Gain-specific 2H / 2I checks for HI=3 genes inside a Duplication
    intragenic_hi3_in_dup = []
    if cnv_type == "DUP":
        whole_hi3 = [g["symbol"] for g in protein_coding_genes if g["hi_score"] == "3" and g["coverage_type"] == "whole_gene"]
        intragenic_hi3_in_dup = [g["symbol"] for g in protein_coding_genes if g["hi_score"] == "3" and g["coverage_type"] != "whole_gene"]
        partial_dup_genes = [g["symbol"] for g in protein_coding_genes if g["coverage_type"] != "whole_gene"]
        if whole_hi3:
            acmg_rules.append(
                {
                    "code": "2H",
                    "name": "完整包含单倍剂量不足（HI=3）基因的重复",
                    "status": "met",
                    "points": 0.0,
                    "detail": f"基因 {', '.join(whole_hi3)} 属于缺失敏感（HI=3），但其完整重复本身不计致病分（0 分）。",
                }
            )
        if intragenic_hi3_in_dup:
            acmg_rules.append(
                {
                    "code": "2I / 2E",
                    "name": "重复断点落在 HI=3 基因内部（可能破坏基因读码框）",
                    "status": "needs_review",
                    "points": None,
                    "detail": f"基因 {', '.join(intragenic_hi3_in_dup)} 为 HI=3 且被重复部分覆盖（断点在基因内），若为串联重复导致移码/功能丧失，ACMG 2I 可计 +0.45 至 +0.90 分，须由医生人工核实串联方向与外显子读码框（PVS1）。",
                }
            )
        elif partial_dup_genes:
            acmg_rules.append(
                {
                    "code": "2I / 2E",
                    "name": "重复断点是否落在 HI=3 基因内部",
                    "status": "not_met",
                    "points": 0.0,
                    "detail": f"存在部分覆盖基因（{', '.join(partial_dup_genes[:5])}，断点落在基因内），但均非 ClinGen HI=3 基因（未触发 2I 自动加分，如临床表型高度吻合仍建议核查断点影响）。",
                }
            )

    if benign_regions:
        b_names = ", ".join(r["region_name"] for r in benign_regions[:3])
        acmg_rules.append(
            {
                "code": "2F / 4O",
                "name": "命中 ClinGen 已确认良性人群多态区（HI/TS=40）",
                "status": "needs_review",
                "points": None,
                "detail": f"与 ClinGen 良性人群对照区重叠（{b_names}），可作为良性人群线索由医生核对起止范围与覆盖度（系统不自动扣分）。",
            }
        )
    # Section 3: Evaluation of Gene Number (Riggs et al. 2020)
    if cnv_type == "DEL":
        if pc_count >= 35:
            sec3_code, sec3_pts, sec3_desc = "3C", 0.90, f"缺失覆盖 {pc_count} 个蛋白编码基因（≥35 个，+0.90 分）"
        elif pc_count >= 25:
            sec3_code, sec3_pts, sec3_desc = "3B", 0.45, f"缺失覆盖 {pc_count} 个蛋白编码基因（25–34 个，+0.45 分）"
        else:
            sec3_code, sec3_pts, sec3_desc = "3A", 0.0, f"缺失覆盖 {pc_count} 个蛋白编码基因（0–24 个，0.00 分）"
    else:
        if pc_count >= 50:
            sec3_code, sec3_pts, sec3_desc = "3C", 0.90, f"重复覆盖 {pc_count} 个蛋白编码基因（≥50 个，+0.90 分）"
        elif pc_count >= 35:
            sec3_code, sec3_pts, sec3_desc = "3B", 0.45, f"重复覆盖 {pc_count} 个蛋白编码基因（35–49 个，+0.45 分）"
        else:
            sec3_code, sec3_pts, sec3_desc = "3A", 0.0, f"重复覆盖 {pc_count} 个蛋白编码基因（0–34 个，0.00 分）"

    auto_score += sec3_pts
    acmg_rules.append(
        {
            "code": sec3_code,
            "name": "Section 3：蛋白编码基因数量评分",
            "status": "met",
            "points": sec3_pts,
            "detail": sec3_desc + "（注：此处按 Ensembl 蛋白编码基因计数，官方指南严格以 RefSeq 为准）。",
        }
    )

    # Section 4 & 5: Explicitly marked as unreviewed (NEVER silently 0!)
    acmg_rules.append(
        {
            "code": "4A–4O",
            "name": "Section 4：文献病例、人群良性频率（4O: -1.00 / 4N: -0.90）",
            "status": "needs_review",
            "points": None,
            "detail": "需结合同方向、功能等价的正常人群频率（>1% 良性多态性 4O 可减至 -1.00）及发表病例由专业人员审核，本工具不自动扣分/加分。",
        }
    )
    acmg_rules.append(
        {
            "code": "5A–5H",
            "name": "Section 5：父母遗传来源（新发/遗传）与表型共分离",
            "status": "needs_review",
            "points": None,
            "detail": "需结合父母外周血验证结果与胎儿超声/表型综合判断（未知来源 5F 为 0 分，但不代表评估已完结）。",
        }
    )

    auto_score = round(auto_score, 2)
    if auto_score >= 0.99:
        prelim_tier = "自动化子集已达致病阈值（≥0.99），请尽快就医遗传咨询"
        tier_level = "high"
    elif auto_score >= 0.90:
        prelim_tier = "自动化子集达可能致病阈值（0.90–0.98），需重点遗传咨询"
        tier_level = "elevated"
    elif auto_score > -0.90:
        prelim_tier = "自动化子集落在 VUS 区间（-0.89 ~ +0.89），尚未发现明确剂量致病证据"
        tier_level = "uncertain"
    else:
        prelim_tier = "自动化子集偏良性区间（≤-0.90），仍需医生核查"
        tier_level = "low"

    # 6. Build 6-Dimension Parent-Friendly Evidence Cards (Evidence States, NOT misleading green="safe"!)
    # Dim 1: Gene-Disease Validity
    strong_disease_genes = [
        g for g in protein_coding_genes if g["gencc_best_validity"] in ("Definitive", "Strong", "Moderate")
    ]
    if strong_disease_genes:
        d1_state = "attention"
        d1_badge = "存在已知疾病相关基因（需结合机制看）"
        d1_value = f"{len(strong_disease_genes)} / {pc_count} 个蛋白编码基因在 GenCC 有中等及以上疾病关联"
        d1_summary = (
            f"涉及 {', '.join(g['symbol'] for g in strong_disease_genes[:5])}。"
            "注意：基因与某种疾病相关 ≠ 本次缺失/重复就会导致该病，必须同时看下方的「遗传方式」和「剂量敏感性（HI/TS）」。"
        )
    elif pc_count == 0:
        d1_state = "insufficient"
        d1_badge = "未发现蛋白编码基因"
        d1_value = "0 个蛋白编码基因"
        d1_summary = "该片段内没有蛋白编码基因，但仍需医生确认是否影响已知非编码调控元件。"
    else:
        d1_state = "insufficient"
        d1_badge = "暂未发现强疾病关联基因"
        d1_value = f"0 / {pc_count} 个基因在 GenCC 有强/明确疾病关联"
        d1_summary = "在 GenCC 开源数据库中暂未查到明确单基因病关联（注：GenCC 不含 OMIM 专属记录，建议顺手点下方 OMIM 外链复核）。"

    # Dim 2: Length & Gene Count
    ref_kb = del_ref_kb if cnv_type == "DEL" else dup_ref_kb
    exceeds_ref = length_kb >= ref_kb
    d2_state = "attention" if (exceeds_ref or sec3_pts > 0) else "insufficient"
    d2_badge = "超过参考长度或基因数较多" if (exceeds_ref or sec3_pts > 0) else "片段较短且基因数较少"
    d2_value = f"{length_kb:,.2f} kb（{length_mb:.3f} Mb）｜蛋白编码基因 {pc_count} 个（ACMG Section 3：{sec3_pts:+.2f} 分）"
    d2_summary = (
        f"参考线对比（{'缺失' if cnv_type == 'DEL' else '重复'} ≥ {int(ref_kb)} kb）："
        f"{'是（超过参考线）' if exceeds_ref else '否（低于参考线）'}。"
        "说明：国内部分三甲医院对较短的 VUS 微重复/微缺失不上报，这是医院报告策略而非国际致病判定标准；ACMG 官方按「蛋白编码基因数量」打分。"
    )

    # Dim 3: Mode of Inheritance (AR / AD / XL) — weight Definitive/Strong/Moderate ahead of Supportive/Limited
    strong_mois = set()
    weak_mois = set()
    all_mois = set()
    for g in protein_coding_genes:
        strong_mois.update(g["strong_moi_codes"])
        weak_mois.update(g["weak_moi_codes"])
        all_mois.update(g["moi_codes"])
    is_chr_x = chrom == "X"
    dom_set = {"AD", "XLD", "SD"}
    if strong_mois & dom_set:
        d3_state = "attention"
        d3_badge = "包含显性遗传（AD/XLD）相关基因"
        d3_value = f"中等及以上证据涉及：{', '.join(sorted(strong_mois))}"
        d3_summary = "区间内包含常染色体显性或 X 连锁显性相关基因（GenCC 中等及以上证据），需重点结合该基因的致病机制（功能丧失 vs 增益）和 HI/TS 评分评估。"
    elif is_chr_x or "XL" in strong_mois or "XLR" in strong_mois:
        d3_state = "attention"
        d3_badge = "涉及 X 连锁基因（需结合胎儿性别）"
        d3_value = f"位于 chr{chrom}，涉及遗传方式：{', '.join(sorted(all_mois)) or 'X 染色体'}"
        d3_summary = "X 染色体上的变异在男胎（单条 X）和女胎中表现不同，需由遗传咨询医生结合胎儿性别与 X 失活情况判读。"
    elif "AR" in strong_mois:
        d3_state = "low_signal"
        d3_badge = "主要关联基因为隐性遗传（AR）"
        weak_dom_note = "（另见低级别/支持性 AD 记录，已列于下方基因明细供医生核对）" if (weak_mois & dom_set) else ""
        d3_value = f"是（中等及以上证据均为常染色体隐性 AR）{weak_dom_note}"
        d3_summary = (
            "常染色体隐性基因通常需要两条染色体上的拷贝同时异常才会发病，单条染色体上的杂合重复/缺失风险明显低于显性基因。"
            "医学边界提醒：若为缺失或基因内破坏性重复，仍存在与另一条染色体上点突变构成复合杂合的可能。"
        )
    elif all_mois & dom_set:
        d3_state = "insufficient"
        d3_badge = "仅见低级别/有限证据的显性记录"
        d3_value = f"低级别证据涉及：{', '.join(sorted(all_mois))}"
        d3_summary = "仅在 GenCC 低级别/有限证据条目中出现显性遗传标注，尚未达到中等及以上共识，建议结合 OMIM 外链与医生核对。"
    elif "AR" in all_mois:
        d3_state = "low_signal"
        d3_badge = "已知关联基因均为隐性遗传（AR）"
        d3_value = "是（涉及基因已知遗传方式为常染色体隐性 AR）"
        d3_summary = "常染色体隐性基因通常需要两条染色体上的拷贝同时异常才会发病，单条染色体上的杂合重复/缺失风险明显低于显性基因。"
    else:
        d3_state = "not_assessed"
        d3_badge = "暂无明确遗传方式记录"
        d3_value = "GenCC 中暂无明确 AD/AR/XL 记录"
        d3_summary = "区间内基因目前没有录入明确的孟德尔遗传方式，建议点下方 OMIM 外链二次核对。"

    # Dim 4: Dosage Sensitivity (HI for DEL, TS for DUP) — strict 3-state (sensitive / evaluated-insensitive / unreviewed)
    best_dosage_gene = protein_coding_genes[0] if protein_coding_genes else None
    has_ts3_or_hi3 = bool(complete_3_genes or complete_3_regions or partial_3_genes or partial_3_regions)
    has_score_2 = any(g[dir_key] == "2" for g in protein_coding_genes) or any(r[dir_key] == "2" for r in matched_regions)
    has_score_1 = any(g[dir_key] == "1" for g in protein_coding_genes) or any(r[dir_key] == "1" for r in matched_regions)
    all_genes_evaluated_insensitive = (
        (pc_count > 0 and all(g[dir_key] in ("0", "40") for g in protein_coding_genes))
        or (pc_count == 0 and len(benign_regions) > 0)
    )

    if has_ts3_or_hi3:
        d4_state = "high"
        d4_badge = f"明确剂量敏感（{'HI=3' if cnv_type == 'DEL' else 'TS=3'}）"
        d4_value = f"是（命中 ClinGen {'HI=3' if cnv_type == 'DEL' else 'TS=3'} 基因或区域）"
        d4_summary = "该片段命中了 ClinGen 专家组已充分证实的剂量敏感基因或经典综合征区域，属于明确高风险信号，请务必尽快面诊产前诊断/遗传咨询专家。"
    elif has_score_2 or has_score_1 or intragenic_hi3_in_dup:
        d4_state = "attention"
        d4_badge = "存在新兴/少量证据或断点警示"
        d4_value = "未达 HI/TS=3，但存在 1–2 分或基因内 HI=3 断点重叠"
        d4_summary = "虽然没有命中 3 分明确敏感基因，但存在 1/2 分初步证据或重复断点落在 HI=3 基因内，建议请医生人工复核外显子与断点影响。"
    elif all_genes_evaluated_insensitive:
        d4_state = "low_signal"
        d4_badge = "ClinGen 已评定不敏感（0/40 分）"
        d4_value = f"已评不敏感（涉及基因均在 ClinGen 完成评审且为 0/40 分）"
        d4_summary = f"涉及基因均已由 ClinGen 专家组评审，当前无{'缺失（HI）' if cnv_type == 'DEL' else '重复（TS）'}剂量敏感证据（0/40 分）。"
    else:
        d4_state = "not_assessed"
        top_label = best_dosage_gene["relevant_dosage_label"] if best_dosage_gene else "无蛋白编码基因"
        d4_badge = "ClinGen 暂未评审 / 未收录"
        d4_value = f"暂未评审（未命中 {'HI=3' if cnv_type == 'DEL' else 'TS=3'}；首要状态：{top_label}）"
        d4_summary = (
            f"在 ClinGen 基因库和综合征区域库中，涉及基因尚未完成正式{'缺失（HI）' if cnv_type == 'DEL' else '重复（TS）'}剂量敏感评审。"
            "注意：「暂未评审 / 未收录」不等于「已审定不敏感（TS/HI=0 或 40）」，仅代表目前暂无 ClinGen 官方评审结论。"
        )
    # Dim 5: ACMG/ClinGen Evidence Score
    d5_state = "high" if tier_level == "high" else ("attention" if tier_level == "elevated" else "insufficient")
    d5_badge = f"自动化规则小计：{auto_score:+.2f} 分（待人工补全）"
    d5_value = f"{auto_score:+.2f} 分（ACMG VUS 区间为 -0.89 ~ +0.89）"
    d5_summary = (
        "ACMG/ClinGen 分值不是“异常概率”，而是医学证据的加减总分（致病≥+0.99，可能致病 +0.90~+0.98，VUS -0.89~+0.89，良性≤-0.99）。"
        "0 分表示目前既没有够格的致病证据，也没有够格的良性人群证据；最终分级仍须由医生补齐文献（Section 4）与家系验证（Section 5）。"
    )

    # Dim 6: Population Frequency (gnomAD-SV) & ClinVar
    if gnomad_sv["status"] == "ok":
        ho_cnt = gnomad_sv["high_overlap_count"]
        ho_af = gnomad_sv["high_overlap_max_af"]
        sd_cnt = gnomad_sv["same_dir_count"]
        sd_af = gnomad_sv["any_same_dir_max_af"]
        if gnomad_sv["common_1pct_hit"]:
            d6_state = "low_signal"
            d6_badge = f"人群常见（≥1%）：最高 AF {ho_af * 100:.2f}%"
            d6_value = f"gnomAD-SV 同向互重叠 ≥50% 共 {ho_cnt} 条（最高 AF = {ho_af * 100:.3f}%）；可能符合 ACMG 4O（需人工核对）"
            d6_summary = (
                f"在 {gnomad_sv['dataset_label']} 中查到同方向、坐标互重叠 ≥50% 且等位基因频率 ≥1% 的 PASS 变异。"
                "注意：是否能按 ACMG 4O 减分（-1.00）须由医生核对起止断点与基因外显子等价性，本工具不自动扣分。"
            )
        elif ho_cnt > 0:
            d6_state = "low_signal" if (ho_af is not None and ho_af >= 0.001) else "insufficient"
            d6_badge = f"人群库见同向高重叠 {ho_cnt} 条（最高 {ho_af * 100:.3f}%）"
            d6_value = f"gnomAD-SV 同向互重叠 ≥50% 共 {ho_cnt} 条（最高 AF = {ho_af * 100:.4f}%）；全部同向重叠 {sd_cnt} 条"
            d6_summary = (
                f"在 {gnomad_sv['dataset_label']} 中查到同方向、坐标互重叠 ≥50% 的记录（频率 <1% 属人群罕见/低频变异，未达 4O 常见多态性阈值）。"
                "同时可结合下方 ClinVar 与 DGV 外链核对样本量与对照人群情况。"
            )
        elif sd_cnt > 0:
            d6_state = "insufficient"
            d6_badge = f"仅见部分重叠 {sd_cnt} 条（互重叠 <50%）"
            d6_value = f"gnomAD-SV 同向互重叠 ≥50% 为 0 条；局部同向重叠 {sd_cnt} 条（最高 AF = {sd_af * 100:.4f}%）"
            d6_summary = (
                f"在 {gnomad_sv['dataset_label']} 中未见与本片段坐标高度一致（互重叠 ≥50%）的记录，仅存在片段更短或更长的局部重叠。"
                "注意：gnomAD 未查到 ≠ 致病证据（罕见良性变异也可能不在库中）。"
            )
        else:
            d6_state = "insufficient"
            d6_badge = "gnomAD-SV 未查到同向重叠记录"
            d6_value = f"gnomAD-SV 同向重叠 0 条（该区段全部 SV 共 {gnomad_sv['total_region_svs']} 条）"
            d6_summary = (
                f"在 {gnomad_sv['dataset_label']} 中未查到同方向的{'缺失' if cnv_type == 'DEL' else '重复'}记录。"
                "注意：gnomAD 样本规模有限，库里未查到不代表致病，建议同时点下方 DGV 外链复核。"
            )
    else:
        d6_state = "not_assessed"
        d6_badge = "gnomAD-SV 实时查询暂不可用"
        d6_value = gnomad_sv.get("error") or "请点击下方 gnomAD-SV / DGV 外链直接查询"
        d6_summary = "当前网络请求 gnomAD-SV 接口超时或受限，不影响本机离线 ClinGen/GenCC/Orphanet 规则判读。"

    dimensions = [
        {"id": 1, "title": "1. 基因与疾病关联", "state": d1_state, "badge": d1_badge, "value": d1_value, "summary": d1_summary},
        {"id": 2, "title": "2. 片段长度与基因数量", "state": d2_state, "badge": d2_badge, "value": d2_value, "summary": d2_summary},
        {"id": 3, "title": "3. 遗传方式（隐性 AR / 显性 AD）", "state": d3_state, "badge": d3_badge, "value": d3_value, "summary": d3_summary},
        {"id": 4, "title": f"4. {'单倍剂量不足（HI）' if cnv_type == 'DEL' else '三倍剂量敏感（TS）'}", "state": d4_state, "badge": d4_badge, "value": d4_value, "summary": d4_summary},
        {"id": 5, "title": "5. ACMG/ClinGen 证据评分", "state": d5_state, "badge": d5_badge, "value": d5_value, "summary": d5_summary},
        {"id": 6, "title": "6. 正常人群频率（gnomAD-SV）", "state": d6_state, "badge": d6_badge, "value": d6_value, "summary": d6_summary},
    ]

    # 6B. Structured 6-Axis Radar & Concise Card Data (0-5 deterministic attention level, zero AI)
    has_def_strong = any(g["gencc_best_validity"] in ("Definitive", "Strong") for g in protein_coding_genes)
    if pc_count == 0:
        ax1_lv, ax1_yn, ax1_val, ax1_tip = 0, "无编码基因", "0 个基因", "不含蛋白编码基因"
    elif has_def_strong:
        ax1_lv, ax1_yn, ax1_val, ax1_tip = 4, "有强关联", f"{len(strong_disease_genes)}/{pc_count} 个关联", "含明确/强关联基因，需结合机制"
    elif strong_disease_genes:
        ax1_lv, ax1_yn, ax1_val, ax1_tip = 3, "有中等关联", f"{len(strong_disease_genes)}/{pc_count} 个关联", "有中等疾病关联，不等于本次致病"
    else:
        ax1_lv, ax1_yn, ax1_val, ax1_tip = 1, "暂未见关联", f"0/{pc_count} 个关联", "GenCC 中暂未查到强疾病关联"

    len_ratio = length_kb / max(1.0, ref_kb)
    len_disp = f"{length_mb:.2f} Mb" if length_kb >= 1000 else f"{length_kb:.1f} kb"
    if len_ratio >= 2.0:
        ax2_lv, ax2_yn, ax2_tip = 5, "较长：是", f"超产前常见参考线({int(ref_kb)}kb)两倍以上（报告习惯，非生物学红线）"
    elif len_ratio >= 1.0:
        ax2_lv, ax2_yn, ax2_tip = 4, "较长：是", f"超过产前常见参考线({int(ref_kb)}kb，实验室报告习惯，非生物学红线)"
    elif len_ratio >= 0.5:
        ax2_lv, ax2_yn, ax2_tip = 2, "较长：否", f"低于产前常见参考线({int(ref_kb)}kb，实验室报告习惯，非生物学红线)"
    else:
        ax2_lv, ax2_yn, ax2_tip = 1, "较长：否", f"远低于产前常见参考线({int(ref_kb)}kb，实验室报告习惯，非生物学红线)"

    if sec3_pts >= 0.90:
        ax3_lv, ax3_yn, ax3_tip = 5, f"ACMG {sec3_pts:+.2f}", f"基因数达高风险计数阈值（≥{35 if cnv_type == 'DEL' else 50} 个，3C，+0.90 分）"
    elif sec3_pts >= 0.45:
        ax3_lv, ax3_yn, ax3_tip = 4, f"ACMG {sec3_pts:+.2f}", f"基因数达中等计数阈值（{'25–34' if cnv_type == 'DEL' else '35–49'} 个，3B，+0.45 分）"
    elif pc_count >= 10:
        ax3_lv, ax3_yn, ax3_tip = 2, "ACMG +0.00", "含一定数量基因，未达加分线"
    elif pc_count >= 1:
        ax3_lv, ax3_yn, ax3_tip = 1, "ACMG +0.00", "涉及蛋白编码基因极少"
    else:
        ax3_lv, ax3_yn, ax3_tip = 0, "ACMG +0.00", "无蛋白编码基因"

    if strong_mois & dom_set:
        ax4_lv, ax4_yn, ax4_val, ax4_tip = 4, "含显性 AD", " / ".join(sorted(strong_mois)), "含显性遗传基因，需核对机制"
    elif is_chr_x or "XL" in strong_mois or "XLR" in strong_mois:
        ax4_lv, ax4_yn, ax4_val, ax4_tip = 3, "X 连锁", "XL", "需结合胎儿性别判读"
    elif "AR" in strong_mois or "AR" in all_mois:
        ar_tip = "已知疾病多为隐性（需结合重复是否影响基因结构）" if cnv_type == "DUP" else "已知疾病多为隐性，单拷贝缺失携带风险较低"
        ax4_lv, ax4_yn, ax4_val, ax4_tip = 1, "隐性：是", "AR（隐性）", ar_tip
    elif all_mois & dom_set:
        ax4_lv, ax4_yn, ax4_val, ax4_tip = 2, "低级 AD 记录", "仅低级记录", "仅见低级别记录，未达共识"
    else:
        ax4_lv, ax4_yn, ax4_val, ax4_tip = 1, "暂无记录", "未注明", "GenCC 暂无明确遗传方式"

    dosage_short = "单倍剂量不足 HI" if cnv_type == "DEL" else "三倍剂量敏感 TS"
    dir_tag = "HI" if cnv_type == "DEL" else "TS"
    if has_ts3_or_hi3:
        ax5_lv, ax5_yn, ax5_val, ax5_tip = 5, "明确敏感", f"{dir_tag}=3 命中", "命中已知剂量敏感基因/区域"
    elif has_score_2 or has_score_1 or intragenic_hi3_in_dup:
        ax5_lv, ax5_yn, ax5_val, ax5_tip = 3, "需人工核查", "新兴/断点内", "存在新兴证据或断点落入 HI=3 基因"
    elif all_genes_evaluated_insensitive:
        ax5_lv, ax5_yn, ax5_val, ax5_tip = 1, "已评不敏感", f"{dir_tag}=0/40", "ClinGen 已评审，无剂量敏感证据"
    else:
        ax5_lv, ax5_yn, ax5_val, ax5_tip = 1, "暂未评审", f"{dir_tag} 未收录/待评", "ClinGen 暂未评审（未收录 ≠ 已证实不敏感）"
    if gnomad_sv["status"] == "ok":
        if gnomad_sv["common_1pct_hit"]:
            ax6_lv, ax6_yn, ax6_val, ax6_tip = 1, "人群常见", f"AF {gnomad_sv['high_overlap_max_af']*100:.2f}%", "正常人常见(≥1%)，强支持良性"
        elif gnomad_sv["high_overlap_count"] > 0:
            ax6_lv, ax6_yn, ax6_val, ax6_tip = 2, "正常人少见", f"AF {gnomad_sv['high_overlap_max_af']*100:.3f}%", f"人群库见 {gnomad_sv['high_overlap_count']} 条高重叠（少见≠致病）"
        elif gnomad_sv["same_dir_count"] > 0:
            ax6_lv, ax6_yn, ax6_val, ax6_tip = 2, "仅局部重叠", f"局部 {gnomad_sv['same_dir_count']} 条", "无完全一致记录（≠致病，待结合其他项）"
        else:
            ax6_lv, ax6_yn, ax6_val, ax6_tip = 3, "库中未见", "库中 0 条", "正常人库未收录（≠致病，仅无法靠人群排除）"
    else:
        ax6_lv, ax6_yn, ax6_val, ax6_tip = 2, "暂不可用", "查询超时", "可点外链直接查 gnomAD/DGV"

    radar_axes = [
        {"key": "disease", "label": "基因致病性", "level": ax1_lv, "yes_no": ax1_yn, "short_value": ax1_val, "state": d1_state, "tip": ax1_tip},
        {"key": "length", "label": "片段长度", "level": ax2_lv, "yes_no": ax2_yn, "short_value": len_disp, "state": "attention" if exceeds_ref else "low_signal", "tip": ax2_tip},
        {"key": "genes", "label": "基因数量", "level": ax3_lv, "yes_no": ax3_yn, "short_value": f"{pc_count} 个基因", "state": "high" if sec3_pts >= 0.9 else ("attention" if sec3_pts >= 0.45 else "low_signal"), "tip": ax3_tip},
        {"key": "moi", "label": "遗传方式", "level": ax4_lv, "yes_no": ax4_yn, "short_value": ax4_val, "state": d3_state, "tip": ax4_tip},
        {"key": "dosage", "label": dosage_short, "level": ax5_lv, "yes_no": ax5_yn, "short_value": ax5_val, "state": d4_state, "tip": ax5_tip},
        {"key": "pop", "label": "正常人群对照", "level": ax6_lv, "yes_no": ax6_yn, "short_value": ax6_val, "state": d6_state, "tip": ax6_tip},
    ]

    if tier_level == "high":
        short_verdict = "命中明确致病证据，请尽快就医遗传咨询"
    elif tier_level == "elevated":
        short_verdict = "存在较高致病信号，需医生重点评估"
    else:
        short_verdict = "暂未发现明确致病证据（典型 VUS 区间）"

    # 7. Rule-generated "Questions to ask your genetic counselor" (pure deterministic rules!)
    doctor_questions = []
    if protein_coding_genes:
        top_syms = "、".join(g["symbol"] for g in protein_coding_genes[:3])
        doctor_questions.append(
            f"这份报告覆盖了 {pc_count} 个蛋白编码基因（主要是 {top_syms}），结合我院使用的数据库，这些基因的{'缺失' if cnv_type == 'DEL' else '重复'}目前有没有明确致病案例？"
        )
    if any(g["coverage_type"] != "whole_gene" for g in protein_coding_genes):
        doctor_questions.append(
            "这个变异的断点落在基因内部（部分覆盖），实验室是否评估过它会不会破坏基因读码框，还是大概率不影响正常拷贝的功能？"
        )
    if "AR" in all_mois and "AD" not in all_mois:
        doctor_questions.append(
            "涉及的已知基因主要是常染色体隐性遗传（AR），在目前没有超声结构异常的前提下，我们有没有必要额外做全外显子（WES）去查另一条染色体上是否存在点突变？"
        )
    if not has_ts3_or_hi3:
        doctor_questions.append(
            "如果做了父母外周血溯源验证，查出是「遗传自父母」还是「新发（de novo）」，这两种结果分别会如何改变后续产检或妊娠决策？"
        )
    doctor_questions.append(
        "结合我们目前的胎儿超声/核型等其他检查结果，后续只需要常规超声随访即可，还是需要做针对性的专项检查？"
    )

    return {
        "input": {
            "build": build,
            "chrom": chrom,
            "start": start,
            "end": end,
            "type": cnv_type,
            "type_zh": "微缺失 / 缺失（DEL）" if cnv_type == "DEL" else "微重复 / 重复（DUP）",
            "length_bp": length_bp,
            "length_kb": length_kb,
            "length_mb": length_mb,
            "del_threshold_kb": del_ref_kb,
            "dup_threshold_kb": dup_ref_kb,
        },
        "summary": {
            "protein_coding_count": pc_count,
            "non_coding_count": len(non_coding_genes),
            "matched_region_count": len(matched_regions),
            "benign_region_count": len(benign_regions),
            "auto_score": auto_score,
            "prelim_tier": prelim_tier,
            "tier_level": tier_level,
            "short_verdict": short_verdict,
        },
        "dimensions": dimensions,
        "radar_axes": radar_axes,
        "acmg_rules": acmg_rules,
        "genes": protein_coding_genes,
        "non_coding_genes": non_coding_genes,
        "regions": matched_regions,
        "benign_regions": benign_regions,
        "clinvar": clinvar,
        "gnomad_sv": gnomad_sv,
        "deep_links": build_deep_links(build, chrom, start, end, cnv_type),
        "doctor_questions": doctor_questions,
        "provenance": {
            "metadata": get_metadata(),
            "ensembl_cached": ens_from_cache,
            "disclaimer": "本工具为纯规则数据检索与科普辅助页面（不使用任何 AI 生成诊断），仅用于帮助家长理解报告术语、汇总公开权威数据库信息及准备遗传咨询问题，不能替代产前诊断医生或临床遗传学专家的正式判读。",
        },
    }, 200


class CNVHandler(SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=STATIC_DIR, **kwargs)

    def end_headers(self):
        if self.path.startswith("/index.html") or self.path == "/":
            self.send_header("Cache-Control", "no-cache, no-store, must-revalidate")
            self.send_header("Pragma", "no-cache")
        super().end_headers()

    def _send_json(self, data, status=200):
        body = json.dumps(data, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if self.path == "/api/health":
            db_ready = os.path.exists(DB_PATH)
            meta = get_metadata() if db_ready else {}
            self._send_json({"status": "ok", "db_ready": db_ready, "metadata": meta, "sync": SYNC_STATE})
            return
        if self.path == "/" or self.path.startswith("/?"):
            self.path = "/index.html"
        return super().do_GET()

    def do_POST(self):
        length = int(self.headers.get("Content-Length", 0))
        raw = self.rfile.read(length) if length > 0 else b"{}"
        try:
            payload = json.loads(raw.decode("utf-8"))
        except Exception:
            self._send_json({"error": "JSON 请求格式错误"}, 400)
            return

        if self.path == "/api/parse":
            parsed = parse_report_text(payload.get("text") or "")
            self._send_json(parsed, 200)
            return

        if self.path == "/api/analyze":
            if not os.path.exists(DB_PATH):
                self._send_json({"error": "本地权威数据库正在首次初始化同步中，请约 1 分钟后刷新重试。"}, 503)
                return
            result, status = analyze_cnv(payload)
            self._send_json(result, status)
            return

        self._send_json({"error": "Not found"}, 404)

    def log_message(self, format, *args):
        # Privacy: do not log genomic coordinates in query/body
        pass


def _bootstrap_db():
    os.makedirs(DATA_DIR, exist_ok=True)
    if not os.path.exists(DB_PATH) and os.path.exists(BUNDLED_DB_PATH) and os.path.abspath(BUNDLED_DB_PATH) != os.path.abspath(DB_PATH):
        shutil.copy2(BUNDLED_DB_PATH, DB_PATH)


def _db_age_hours():
    if not os.path.exists(DB_PATH):
        return float("inf")
    try:
        synced_at = get_metadata().get("synced_at", "")
        dt = datetime.datetime.strptime(synced_at, "%Y-%m-%d %H:%M UTC").replace(tzinfo=datetime.timezone.utc)
        return (datetime.datetime.now(datetime.timezone.utc) - dt).total_seconds() / 3600.0
    except Exception:
        return float("inf")


def _run_db_sync():
    if not os.path.exists(SYNC_SCRIPT):
        return
    with SYNC_LOCK:
        if SYNC_STATE["running"]:
            return
        SYNC_STATE["running"] = True
    try:
        env = os.environ.copy()
        env["DATA_DIR"] = DATA_DIR
        cmd = [sys.executable, SYNC_SCRIPT, "--cleanup-raw"]
        proc = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=600)
        SYNC_STATE["last_run_utc"] = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
        SYNC_STATE["last_error"] = None if proc.returncode == 0 else (proc.stderr or proc.stdout)[-400:]
    except Exception as e:
        SYNC_STATE["last_error"] = str(e)
    finally:
        SYNC_STATE["running"] = False


def _start_auto_sync_thread():
    try:
        interval_hours = float(os.environ.get("AUTO_SYNC_HOURS", "24"))
    except ValueError:
        interval_hours = 24.0
    if interval_hours <= 0:
        return

    def _loop():
        while True:
            age = _db_age_hours()
            if age >= interval_hours:
                _run_db_sync()
                sleep_sec = max(300.0, interval_hours * 3600.0)
            else:
                sleep_sec = max(300.0, (interval_hours - age) * 3600.0)
            time.sleep(min(sleep_sec, 3600.0))

    t = threading.Thread(target=_loop, name="db-auto-sync", daemon=True)
    t.start()


def main():
    _bootstrap_db()
    _start_auto_sync_thread()
    port = int(os.environ.get("PORT", "8765"))
    host = os.environ.get("HOST", "127.0.0.1")
    server = ThreadingHTTPServer((host, port), CNVHandler)
    print(f"CNV Helper running at http://{host}:{port} (DATA_DIR={DATA_DIR})", flush=True)
    server.serve_forever()


if __name__ == "__main__":
    main()
