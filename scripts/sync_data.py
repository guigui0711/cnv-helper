#!/usr/bin/env python3
"""
Download official public CNV/VUS reference datasets (no AI) and build a local SQLite index:
  - ClinGen Gene Curation List (GRCh37 & GRCh38) [CC0]
  - ClinGen Region Curation List (GRCh37 & GRCh38) [CC0]
  - GenCC Gene-Disease Validity & Mode of Inheritance TSV [CC0 1.0]
"""

import csv
import datetime
import os
import re
import sqlite3
import sys
import urllib.request
import xml.etree.ElementTree as ET
BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.abspath(os.environ.get("DATA_DIR") or os.path.join(BASE_DIR, "data"))
RAW_DIR = os.path.join(DATA_DIR, "raw")
DB_PATH = os.path.join(DATA_DIR, "cnv.db")

SOURCES = {
    "clingen_gene_GRCh37": ("https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh37.tsv", ".tsv"),
    "clingen_gene_GRCh38": ("https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv", ".tsv"),
    "clingen_region_GRCh37": ("https://ftp.clinicalgenome.org/ClinGen_region_curation_list_GRCh37.tsv", ".tsv"),
    "clingen_region_GRCh38": ("https://ftp.clinicalgenome.org/ClinGen_region_curation_list_GRCh38.tsv", ".tsv"),
    "gencc_submissions": ("https://thegencc.org/download/action/submissions-export-tsv", ".tsv"),
    "orphanet_zh_product1": ("https://www.orphadata.com/data/xml/zh_product1.xml", ".xml"),
    "orphanet_en_product6": ("https://www.orphadata.com/data/xml/en_product6.xml", ".xml"),
    "mondo_orpha_sssom": ("https://purl.obolibrary.org/obo/mondo/mappings/mondo_exactmatch_orphanet.sssom.tsv", ".tsv"),
}

LOC_RE = re.compile(r"^(?:chr)?([0-9]+|X|Y|MT|M):([0-9,]+)-([0-9,]+)$", re.IGNORECASE)


def parse_location(loc: str):
    if not loc:
        return None, None, None
    m = LOC_RE.match(loc.strip())
    if not m:
        return None, None, None
    chrom = m.group(1).upper()
    if chrom == "M":
        chrom = "MT"
    start = int(m.group(2).replace(",", ""))
    end = int(m.group(3).replace(",", ""))
    if start > end:
        start, end = end, start
    return chrom, start, end


def download_file(name: str, url: str, ext: str, reuse: bool = False) -> str:
    os.makedirs(RAW_DIR, exist_ok=True)
    dest = os.path.join(RAW_DIR, f"{name}{ext}")
    if reuse and os.path.exists(dest) and os.path.getsize(dest) > 0:
        print(f"[reuse] {name} -> {dest} ({os.path.getsize(dest):,} bytes)")
        return dest
    print(f"[download] {name} <- {url}")
    req = urllib.request.Request(url, headers={"User-Agent": "cnv-vus-helper/0.2 (non-AI clinical reference)"})
    with urllib.request.urlopen(req, timeout=90) as resp, open(dest, "wb") as out:
        while True:
            chunk = resp.read(65536)
            if not chunk:
                break
            out.write(chunk)
    size = os.path.getsize(dest)
    print(f"  -> saved {dest} ({size:,} bytes)")
    return dest


def init_db(conn: sqlite3.Connection):
    cur = conn.cursor()
    cur.executescript(
        """
        DROP TABLE IF EXISTS metadata;
        DROP TABLE IF EXISTS clingen_genes;
        DROP TABLE IF EXISTS clingen_regions;
        DROP TABLE IF EXISTS gencc_assertions;
        DROP TABLE IF EXISTS orphanet_zh;
        DROP TABLE IF EXISTS orphanet_gene_disease;
        DROP TABLE IF EXISTS mondo_orpha_map;
        CREATE TABLE metadata (
            key TEXT PRIMARY KEY,
            value TEXT NOT NULL
        );

        CREATE TABLE clingen_genes (
            build TEXT NOT NULL,
            gene_symbol TEXT NOT NULL,
            gene_id TEXT,
            cytoband TEXT,
            chrom TEXT,
            start_pos INTEGER,
            end_pos INTEGER,
            hi_score TEXT,
            hi_desc TEXT,
            ts_score TEXT,
            ts_desc TEXT,
            date_evaluated TEXT,
            hi_disease_id TEXT,
            ts_disease_id TEXT
        );
        CREATE INDEX idx_cg_gene_sym ON clingen_genes(build, gene_symbol);
        CREATE INDEX idx_cg_gene_loc ON clingen_genes(build, chrom, start_pos, end_pos);

        CREATE TABLE clingen_regions (
            build TEXT NOT NULL,
            isca_id TEXT NOT NULL,
            region_name TEXT NOT NULL,
            cytoband TEXT,
            chrom TEXT,
            start_pos INTEGER,
            end_pos INTEGER,
            hi_score TEXT,
            hi_desc TEXT,
            ts_score TEXT,
            ts_desc TEXT,
            date_evaluated TEXT,
            hi_disease_id TEXT,
            ts_disease_id TEXT
        );
        CREATE INDEX idx_cg_reg_loc ON clingen_regions(build, chrom, start_pos, end_pos);

        CREATE TABLE gencc_assertions (
            gene_symbol TEXT NOT NULL,
            gene_curie TEXT,
            disease_curie TEXT,
            disease_title TEXT,
            classification_title TEXT,
            moi_title TEXT,
            submitter_title TEXT,
            submitted_run_date TEXT
        );
        CREATE INDEX idx_gencc_gene ON gencc_assertions(gene_symbol);

        CREATE TABLE IF NOT EXISTS api_cache (
            cache_key TEXT PRIMARY KEY,
            payload TEXT NOT NULL,
            created_at TEXT NOT NULL
        );

        CREATE TABLE orphanet_zh (
            orpha_code TEXT PRIMARY KEY,
            name_zh TEXT NOT NULL
        );

        CREATE TABLE orphanet_gene_disease (
            gene_symbol TEXT NOT NULL,
            orpha_code TEXT NOT NULL,
            name_en TEXT
        );
        CREATE INDEX idx_orpha_gene_sym ON orphanet_gene_disease(gene_symbol);

        CREATE TABLE mondo_orpha_map (
            mondo_id TEXT NOT NULL,
            orpha_code TEXT NOT NULL
        );
        CREATE INDEX idx_mondo_id ON mondo_orpha_map(mondo_id);
        """
    )
    conn.commit()


def load_clingen_genes(conn: sqlite3.Connection, build: str, path: str) -> int:
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        header = None
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#Gene Symbol"):
                header = [c.lstrip("#").strip() for c in line.split("\t")]
                continue
            if line.startswith("#") or header is None:
                continue
            parts = line.split("\t")
            rec = dict(zip(header, parts))
            chrom, start, end = parse_location(rec.get("Genomic Location", ""))
            rows.append(
                (
                    build,
                    rec.get("Gene Symbol", "").strip(),
                    rec.get("Gene ID", "").strip(),
                    rec.get("cytoBand", "").strip(),
                    chrom,
                    start,
                    end,
                    rec.get("Haploinsufficiency Score", "").strip(),
                    rec.get("Haploinsufficiency Description", "").strip(),
                    rec.get("Triplosensitivity Score", "").strip(),
                    rec.get("Triplosensitivity Description", "").strip(),
                    rec.get("Date Last Evaluated", "").strip(),
                    rec.get("Haploinsufficiency Disease ID", "").strip(),
                    rec.get("Triplosensitivity Disease ID", "").strip(),
                )
            )
    conn.executemany(
        """
        INSERT INTO clingen_genes (
            build, gene_symbol, gene_id, cytoband, chrom, start_pos, end_pos,
            hi_score, hi_desc, ts_score, ts_desc, date_evaluated, hi_disease_id, ts_disease_id
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """,
        rows,
    )
    conn.commit()
    return len(rows)


def load_clingen_regions(conn: sqlite3.Connection, build: str, path: str) -> int:
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        header = None
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#ISCA ID"):
                header = [c.lstrip("#").strip() for c in line.split("\t")]
                continue
            if line.startswith("#") or header is None:
                continue
            parts = line.split("\t")
            rec = dict(zip(header, parts))
            chrom, start, end = parse_location(rec.get("Genomic Location", ""))
            rows.append(
                (
                    build,
                    rec.get("ISCA ID", "").strip(),
                    rec.get("ISCA Region Name", "").strip(),
                    rec.get("cytoBand", "").strip(),
                    chrom,
                    start,
                    end,
                    rec.get("Haploinsufficiency Score", "").strip(),
                    rec.get("Haploinsufficiency Description", "").strip(),
                    rec.get("Triplosensitivity Score", "").strip(),
                    rec.get("Triplosensitivity Description", "").strip(),
                    rec.get("Date Last Evaluated", "").strip(),
                    rec.get("Haploinsufficiency Disease ID", "").strip(),
                    rec.get("Triplosensitivity Disease ID", "").strip(),
                )
            )
    conn.executemany(
        """
        INSERT INTO clingen_regions (
            build, isca_id, region_name, cytoband, chrom, start_pos, end_pos,
            hi_score, hi_desc, ts_score, ts_desc, date_evaluated, hi_disease_id, ts_disease_id
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """,
        rows,
    )
    conn.commit()
    return len(rows)


def load_gencc(conn: sqlite3.Connection, path: str) -> int:
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for rec in reader:
            sym = (rec.get("gene_symbol") or "").strip()
            if not sym:
                continue
            rows.append(
                (
                    sym,
                    (rec.get("gene_curie") or "").strip(),
                    (rec.get("disease_curie") or "").strip(),
                    (rec.get("disease_title") or "").strip(),
                    (rec.get("classification_title") or "").strip(),
                    (rec.get("moi_title") or "").strip(),
                    (rec.get("submitter_title") or "").strip(),
                    (rec.get("submitted_run_date") or "").strip(),
                )
            )
    conn.executemany(
        """
        INSERT INTO gencc_assertions (
            gene_symbol, gene_curie, disease_curie, disease_title,
            classification_title, moi_title, submitter_title, submitted_run_date
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?)
        """,
        rows,
    )
    conn.commit()
    return len(rows)


def load_orphanet_zh(conn: sqlite3.Connection, path: str) -> int:
    rows = []
    for _, elem in ET.iterparse(path, events=("end",)):
        if elem.tag == "Disorder":
            code_el = elem.find("OrphaCode")
            name_el = elem.find("Name")
            if code_el is not None and name_el is not None and code_el.text and name_el.text:
                rows.append((code_el.text.strip(), name_el.text.strip()))
            elem.clear()
    conn.executemany(
        "INSERT OR REPLACE INTO orphanet_zh (orpha_code, name_zh) VALUES (?, ?)",
        rows,
    )
    conn.commit()
    return len(rows)


def load_orphanet_gene_disease(conn: sqlite3.Connection, path: str) -> int:
    rows = []
    seen = set()
    for _, elem in ET.iterparse(path, events=("end",)):
        if elem.tag == "Disorder":
            code_el = elem.find("OrphaCode")
            name_el = elem.find("Name")
            if code_el is not None and code_el.text:
                orpha_code = code_el.text.strip()
                name_en = name_el.text.strip() if (name_el is not None and name_el.text) else ""
                for sym_el in elem.findall(".//Gene/Smb") + elem.findall(".//Gene/Symbol"):
                    if sym_el.text:
                        sym = sym_el.text.strip()
                        key = (sym, orpha_code)
                        if key not in seen:
                            seen.add(key)
                            rows.append((sym, orpha_code, name_en))
            elem.clear()
    conn.executemany(
        "INSERT INTO orphanet_gene_disease (gene_symbol, orpha_code, name_en) VALUES (?, ?, ?)",
        rows,
    )
    conn.commit()
    return len(rows)


def load_mondo_orpha_map(conn: sqlite3.Connection, path: str) -> int:
    rows = []
    seen = set()
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        header = None
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\r\n").split("\t")
            if header is None:
                header = parts
                continue
            if len(parts) < 4:
                continue
            subj = parts[0].strip()
            obj = parts[3].strip()
            if subj.startswith("MONDO:") and obj.startswith("Orphanet:"):
                orpha_code = obj.split(":", 1)[1].strip()
                key = (subj, orpha_code)
                if key not in seen:
                    seen.add(key)
                    rows.append(key)
    conn.executemany(
        "INSERT INTO mondo_orpha_map (mondo_id, orpha_code) VALUES (?, ?)",
        rows,
    )
    conn.commit()
    return len(rows)


def _copy_existing_api_cache(old_db: str, new_conn: sqlite3.Connection) -> int:
    if not os.path.exists(old_db):
        return 0
    try:
        old_conn = sqlite3.connect(old_db)
        rows = old_conn.execute("SELECT cache_key, payload, created_at FROM api_cache").fetchall()
        old_conn.close()
        if rows:
            new_conn.executemany(
                "INSERT OR REPLACE INTO api_cache(cache_key, payload, created_at) VALUES (?, ?, ?)",
                rows,
            )
            new_conn.commit()
        return len(rows)
    except Exception:
        return 0


def main():
    reuse = "--reuse-existing" in sys.argv
    cleanup_raw = "--cleanup-raw" in sys.argv
    os.makedirs(DATA_DIR, exist_ok=True)
    paths = {}
    for name, (url, ext) in SOURCES.items():
        paths[name] = download_file(name, url, ext, reuse=reuse)

    tmp_db = f"{DB_PATH}.tmp.{os.getpid()}"
    if os.path.exists(tmp_db):
        os.remove(tmp_db)

    conn = sqlite3.connect(tmp_db)
    try:
        init_db(conn)
        counts = {
            "clingen_gene_GRCh37": load_clingen_genes(conn, "GRCh37", paths["clingen_gene_GRCh37"]),
            "clingen_gene_GRCh38": load_clingen_genes(conn, "GRCh38", paths["clingen_gene_GRCh38"]),
            "clingen_region_GRCh37": load_clingen_regions(conn, "GRCh37", paths["clingen_region_GRCh37"]),
            "clingen_region_GRCh38": load_clingen_regions(conn, "GRCh38", paths["clingen_region_GRCh38"]),
            "gencc_assertions": load_gencc(conn, paths["gencc_submissions"]),
            "orphanet_zh": load_orphanet_zh(conn, paths["orphanet_zh_product1"]),
            "orphanet_gene_disease": load_orphanet_gene_disease(conn, paths["orphanet_en_product6"]),
            "mondo_orpha_map": load_mondo_orpha_map(conn, paths["mondo_orpha_sssom"]),
        }
        preserved_cache = _copy_existing_api_cache(DB_PATH, conn)

        now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
        meta = [
            ("synced_at", now),
            ("clingen_source", "https://ftp.clinicalgenome.org/ (CC0)"),
            ("gencc_source", "https://thegencc.org/download (CC0 1.0, excludes OMIM)"),
            ("orphanet_zh_source", "Orphadata zh_product1.xml + en_product6.xml (CC BY 4.0; 中文名库停更于 2020-06)"),
            ("mondo_orpha_source", "Monarch MONDO exactMatch Orphanet SSSOM (CC BY 4.0)"),
            ("gnomad_sv_source", "gnomAD-SV v2.1 (GRCh37) / v4.1 (GRCh38) via GraphQL API (CC0, 本地缓存)"),
            ("ruleset_version", "ACMG-ClinGen-2020-Riggs-Deterministic-Subset-v1.1"),
        ] + [(f"count_{k}", str(v)) for k, v in counts.items()]

        conn.executemany("INSERT INTO metadata(key, value) VALUES (?, ?)", meta)
        conn.commit()
        conn.close()
        os.replace(tmp_db, DB_PATH)
    except Exception:
        conn.close()
        if os.path.exists(tmp_db):
            os.remove(tmp_db)
        raise

    if cleanup_raw and os.path.isdir(RAW_DIR):
        import shutil
        shutil.rmtree(RAW_DIR, ignore_errors=True)

    print("\n=== SQLite database built successfully ===")
    print(f"DB: {DB_PATH} (preserved api_cache: {preserved_cache} rows)")
    for k, v in counts.items():
        print(f"  {k}: {v:,} rows")

if __name__ == "__main__":
    main()
