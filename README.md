# CNV查证助手 (`cnv-helper`)

基于公开权威开源生物信息数据库与确定性规则引擎构建的 **CNV / VUS 染色体拷贝数变异查证工具**（纯规则、零 AI、本地可独立运行）。

> **免责声明**：本项目仅为个人学习与技术实践项目，用于公开基因组学数据的规则检索与展示，**不具备任何临床、医学或基因检测报告的解释能力**，不构成医疗器械、临床诊断、产前诊断或遗传咨询服务。任何医疗与生育决策请务必咨询具备合法执业资质的医疗机构及执业医师。

## 核心功能

- **多格式报告自动识别**：支持国内外常见 CMA / CNV-seq 报告写法，包括 ISCN（`arr[GRCh37] 5q15(94580000_95060000)x3`、双区带、空格千分位、乘号 `×`、全角括号）、CNV-seq（`seq[GRCh37] del(9)(p21.1p21.1)chr9:g.28664150_28789849del`）、RefSeq HGVS（`NC_000009.11:g...`）及 GRCh37 / GRCh38 坐标。
- **6 维客观评估与可视化**：
  1. 基因致病性关联（GenCC + Orphanet 中文病名）
  2. 片段长度评估（默认缺失 `500 kb` / 重复 `1 Mb` 参考线）
  3. 蛋白编码基因数量（Ensembl Overlap API，自动 4.5 Mb 分片支持超大片段）
  4. 遗传方式（区分常染色体显性 AD / 隐性 AR / X 连锁，并区分主流共识与仅支持性记录）
  5. 剂量敏感性（ClinGen HI / TS 评分与已知微缺失/微重复综合征区域）
  6. 正常人群对照（gnomAD-SV 同向重叠与互重叠度过滤）
- **ACMG / ClinGen 2020 自动化规则子集计分**：逐条透明展示触发条款、分值与依据，并标出需人工补齐的 Section 4/5 项。
- **权威数据库一键直达**：ClinGen、GenCC、Ensembl、Orphanet、MONDO、gnomAD-SV、ClinVar、DGV、DECIPHER、OMIM。

## 快速开始

环境要求：Python 3.9+（仅使用标准库，无需额外安装第三方依赖）。

```bash
# 1. 克隆仓库
git clone https://github.com/guigui0711/cnv-helper.git
cd cnv-helper

# 2. 同步公开开源权威数据库到本地 SQLite（data/cnv.db）
python3 scripts/sync_data.py

# 3. 启动本地 Web 服务（默认 http://127.0.0.1:8765）
python3 server.py
```

## 云端部署（通用：ZCode Sites / Docker / Render / Railway / 自有 Linux）

服务已做全平台通用适配，**内置每 24 小时后台自动更新开源数据库线程**（写入临时库后原子切换，保留 `api_cache`，拉取失败不影响线上旧库）：

- **环境变量**：
  - `HOST`：监听地址（本地默认 `127.0.0.1`，`start.sh` / 容器默认 `0.0.0.0`）
  - `PORT`：监听端口（本地默认 `8765`，`start.sh` / 容器默认 `3000`）
  - `DATA_DIR`：SQLite 数据目录（默认 `./data`，云端如 ZCode Sites / Docker 可指向 `/data`）
  - `AUTO_SYNC_HOURS`：自动同步周期（小时，默认 `24`，设为 `0` 关闭）
- **ZCode Sites**：用 [ZCode](https://zcode.z.ai/) 打开本仓库目录，直接运行部署（根目录 `start.sh` 已按 `0.0.0.0:3000` 与 `$DATA_DIR` 规范就绪）。
- **Docker / Render / Railway / Fly.io**：
  ```bash
  docker build -t cnv-helper .
  docker run -p 3000:3000 -v cnv_data:/data cnv-helper
  ```

启动后在浏览器访问 `http://127.0.0.1:8765/` 即可使用。

## 开源数据来源

- [ClinGen Gene & Region Dosage Sensitivity](https://search.clinicalgenome.org/kb/gene-dosage)（CC0）
- [GenCC](https://thegencc.org/)（CC0 1.0，不含 OMIM）
- [Orphanet / Orphadata 中文罕见病库](https://www.orphadata.com/) & [MONDO](https://mondo.monarchinitiative.org/)（CC BY 4.0）
- [Ensembl REST API](https://rest.ensembl.org/)
- [gnomAD-SV](https://gnomad.broadinstitute.org/)（CC0）
- [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/)

## License

[MIT](./LICENSE)
