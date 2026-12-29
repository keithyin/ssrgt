---
name: length-diff-case-analysis
description: 分析两次 run 之间 SSR 分型长度不一致（length inconsistent）的位点，逐位点查清差异来自 SSR 区域、判型阈值、测量/投影还是真实样本差异，并交付自包含的中文 HTML 案例报告。当用户要求“分析分型长度不一致的位点”“查长度不一致的根因”“length diff case analysis”或给出两 run 一致性结果目录要求逐位点排查时使用。
---

# length-diff-case-analysis

## 这个 skill 解决什么问题

同一批样品在两次测序 run（或两种参数/版本）上各跑一次 `ssrgt`，有些 barcode×primer 位点的**分型长度**（`genotype`，如 `59/84`）对不上。本 skill 逐个位点回答三个问题：

1. **差在哪里**：是哪个 SSR 区域（`region`）的长度不同？是整条扩增子模板长度（`template_len`）不同，还是仅仅 SSR 区域长度不同？
2. **为什么差**：差异来自测量/参考投影、判型程序内部阈值、误差模型/面板边界、数据质量，还是两次 run 的真实生物学/采样差异？
3. **怎么处理**：给出证据链、根因分类和可执行的改进建议。

最终交付：一个**自包含中文 HTML 报告**（内嵌 CSS 和 SVG 图表，不依赖网络资源）。

## 必须遵守的输出要求（来自项目 CLAUDE.md）

- **说人话**：不要堆砌没有解释的名词。每个专业名词第一次出现时，用一句日常语言解释清楚（报告顶部的“术语解释”章节要包含常见名词）。
- **给完整上下文序列**：不要只丢零散片段或一句结论。每个案例按固定顺序展开：
  背景（这是哪个样品/引物/两次 run 的什么结果）→ 现象（逐区域对比表 + 分布图）→ 证据（逐条，说明怎么从原始数据验证）→ 推理 → 根因 → 建议。
- 报告使用中文；表格中的英文列名保留原字段名，同时附带中文含义。
- **最终回复里的文件链接必须可点击跳转**：工作区内的文件一律用 Markdown 链接写法，路径相对工作区根目录（例如 `[length_diff_analysis.html](runs/<结果目录>/length_diff_analysis.html)`），不要只用反引号包路径或写绝对路径；工作区外的数据（如 `/data1/...`）无法跳转，用普通路径文字并注明。
- **主图必须是“序列比对结果图”，要让人一眼看懂序列差在哪**：不要用多张同类型的柱状分布图反复堆砌。每个案例的“证据图”核心是一张 **参考序列 vs 两个 run 代表性 reads 的逐碱基比对示意图**（脚本已自动生成）：
  - 上方/第一行是参考序列，彩色底纹标出每个 SSR 区域（R0/R1/R2…）的参考坐标范围和参考长度；
  - 下面每一行是从两个 run 的原始 reads 中按“完整 read 序列”去重后最常见的代表序列，左侧标注该序列长度和它在各 run 中出现的条数；
  - 与参考相同的碱基用灰色弱化，缺失显示红色 `-`，与参考不同的碱基用橙红色，read 中多出的碱基用紫色，便于直接看出重复长度差、缺失/插入发生在哪个区域；
  - 窗口聚焦在各 SSR 区域附近（前后自动带若干侧翼碱基），区域相距远时分成多块，块太长自动分段；
  - 图下必须有“**怎么看**”解释颜色/坐标/行标签含义，以及“**本图要点**”自动汇总两个 run 的主要 read 序列类、条数和占比；可附一个按 read 序列去重的条数统计表。
  - 只有当缺少参考序列或原始 reads 无法画比对图时，才退化为单张“差异区域长度分布图”（横轴长度、纵轴占该 run 有效 reads 的比例，标 15% 阈值和判定等位）。
- `collect_cases.py` 会自动从结果目录的 `run.sh` 找 `--reference-fasta`（也可用 `--reference-fasta` 显式指定），并按 `run_<run>/amplicut/<barcode>__<primer>.fastq` 读取原始 reads 生成 `reference_seq` / `read_seq_classes` 字段。若 `length_diff_cases.json` 是旧版脚本生成的（没有这些字段或 `vec_counts`），先重新运行 `collect_cases.py` 更新数据，再生成 HTML。

## 输入定位（先找齐，再分析）

典型输入目录是 `runs/<结果目录>/`，里面通常有：

- `consistency_all_loci.tsv`：逐位点比较表。关键列：
  - `sample`、`primer`：样品编号（如 `S03`）和引物名（如 `PM20`）。
  - `bc_<run>`：该 run 中这个样品的 barcode 文件名（两次 run 的 barcode 编号通常不同，必须用这一列对应）。
  - `gt_<run>`、`zyg_<run>`：该 run 的分型长度（如 `59/84`）和杂合/纯合状态（`het` = 杂合，两个等位长度不同；`hom` = 纯合，两个等位长度相同；`no_call` = 判不出）。
  - `length_consistent`：SSR 分型长度是否一致（`yes`/`no`）。
  - `het_hom_consistent`：只比较 het/hom、不比较具体长度是否一致。
  - `delta_bp`：两次 run 分型长度差（bp）。
  - `template_len_<run>`、`template_len_consistent`：整条扩增子模板长度及其一致性。
  - `raw_n_reads_<run>`、`n_reads_<run>`：进入分型前/后的 reads 数。
- `run_<run>/calls.tsv`：主结果，含 `genotype`、`zygosity`、`n_reads`、`template_len`、`region_summary`。
  - `region_summary` 形如 `R0:16/21:het:unit=CCAT;R1:20/50:het:unit=AG`：`R0` 是第 0 个 SSR 区域；`16/21` 是该区域分出的长度（bp）；`:het` 是该区域杂合/纯合；`unit=CCAT` 是该区域重复单元（motif）。
- `diagnostics_<run>.jsonl`：逐位点诊断。每条记录有 `barcode`、`primer`、`n_reads`、`template_len`、`raw_len_counts`（整条 read 长度 → 条数），以及 `regions[]`；每个 region 有 `idx`、`start`、`end`、`span`、`motifs`、`unit`、`counts_adj`（校正后的区域长度计数，作图与判型主要看它）、`counts_raw`、`counts_ext`、`counts`。
- `run_<run>/flanks.tsv`、`run_<run>/residual_explanations.tsv`：区域坐标、侧翼序列、残差解释（按需查阅）。
- `run_<run>/amplicut/<barcode>__<primer>.fastq`（或 `primer_cluster/filtered/` 下同名文件）：拆分到“某样品 × 某引物”的原始 reads，用于独立验证。
- 参考序列 FASTA（`--reference-fasta`）、引物表、`run.sh`：需要复算原始序列时使用。

如果目录里没有 `consistency_all_loci.tsv`，先从两次 run 的 `calls.tsv` 按 barcode 对应关系自行生成比较表，或向用户确认输入目录与 barcode 对应表。

## 分析流程（按顺序执行）

### 第 1 步：列出所有长度不一致位点

```bash
python3 .claude/skills/length-diff-case-analysis/scripts/collect_cases.py \
  --result-dir <结果目录> --out <结果目录>/length_diff_cases.json
```

脚本会筛出 `length_consistent == no` 的位点（也兼容 `gt_*` 直接比较），把两次 run 的 barcode、分型结果、逐区域 `region_summary`、逐区域诊断计数和整条 read 长度分布整理成 JSON。先看输出里的 `summary`：总位点数、长度不一致数、仅长度不一致（het/hom 一致）数、het/hom 也不一致数、模板长度不一致数。

### 第 2 步：逐位点定位差异区域

对每个不一致位点：

1. 对比两次 run 的 `region_summary`，逐区域列出长度和 zygosity（杂合/纯合），找出**具体哪个 R 区域不同**。注意多区域位点的总 `genotype` 是各区域分型长度之和（例如 `84 = 16 + 50 + 6 + 12`），先做这种加法核对，再判断是哪个区域造成总长度差。
2. 检查差异区域在两次 run 的 `counts_adj` 分布（脚本已内嵌在 JSON 的 `regions_diag` 里）。把主要长度峰和条数列出来，说明“这次 run 选了哪个峰，那次 run 选了哪个峰”。
3. 如果两次 run 的 `template_len` 不同，单独检查整条 reads 长度分布 `raw_len_counts`，判断是引物修剪/扩增子结构不同，还是模板选取不同；不要和 SSR 区域长度混为一谈。
4. 检查是否存在相位连锁：某区域的长/短等位是否总是和另一个区域的长/短等位同时出现（看 `vec_counts` 或 `counts` 联合分布，必要时读原始 reads）。这决定“总长度差”是不是只由一个区域的单倍型造成。

### 第 3 步：用原始 reads 独立验证（不能只看诊断表）

对每个需要深入解释的位点，对两次 run 分别读取 `amplicut/<barcode>__<primer>.fastq` 做独立核验：

1. 统计 read 长度直方图，与诊断里的 `raw_len_counts` 对照。
2. 如果参考 FASTA 已知，确认差异区域在参考序列上的区间和重复单元（`unit`），直接在 reads 里数重复单元个数，确认诊断长度与序列重复次数对应（例如 R1 = 2 × AG 重复单元数），排除投影/坐标错位。
3. 判断两个相邻长度峰是**同一个等位基因的滑移/测序误差台阶**（PCR stutter：同一段重复在扩增时多一个或少一个重复单元，形成连续小峰），还是**两个真正不同的等位基因/单倍型**：
   - 按两个峰把 reads 分组，比对 SSR 区域外侧序列，找是否有稳定的 SNP/插入缺失差异；
   - 看高峰是否与其他区域的等位完全连锁；
   - 看峰间差值是否等于 unit 的整数倍、是否形成宽多峰阶梯。
4. 检查 reads 数是否偏少、是否有 primer-cluster 过滤/off-target/嵌合等数据质量问题。

### 第 4 步：判定根因类别

每个案例至少归入以下一类（可以叠加次要原因，但给出主根因）：

| 根因类别 | 判断依据 |
|---|---|
| 测量/参考投影差异 | 诊断长度与原始 reads 重复单元数不一致；区域边界/坐标不同；`counts_raw` 与 `counts_adj` 差异被错误带入；侧翼锚定失败。 |
| 判型程序阈值不稳定 | 两次 run 的候选峰其实相同，但 EM（期望最大化：一种按 reads 长度分布反推最可能等位组合的迭代算法）、`het_mode_guard`（杂合模式下把等位从一个相邻峰微调到另一个峰的保护规则）、`het-refine`、宽等位簇中心修正、`modal-guard` 等规则在跨阈值时给出不同单点选择；似然差/字读数随 reads 数或峰比例漂移。 |
| 误差模型/面板边界 | 长等位超过校准面板最大重复数，使用外推的 stutter 误差分布（kernel）；模型对宽峰解释不足，放大相邻峰选择不稳。 |
| 数据质量/采样波动 | 任一 run reads 数少（如 < 100）；primer-cluster 过滤、off-target、嵌合；峰比例差异可用采样波动解释且原始 reads 支持同一基因型。 |
| 真实生物学差异 | 原始 reads 的 SSR 外侧存在稳定单倍型/SNP 差异，确实是不同等位或不同样品，不是程序问题。 |

### 第 5 步：写分析结论并生成 HTML

把逐案例的人工分析写入 `case_analysis.json`（放在结果目录下，结构见下），然后运行：

```bash
python3 .claude/skills/length-diff-case-analysis/scripts/build_report.py \
  --cases <结果目录>/length_diff_cases.json \
  --analysis <结果目录>/case_analysis.json \
  --out <结果目录>/length_diff_analysis.html
```

`case_analysis.json` 格式（键用 `样品|引物`，也支持 `样品·引物`）：

```json
{
  "overview": "整批结果的背景和总体结论（可选）",
  "cases": {
    "S03|PM20": {
      "conclusion": "一句话结论：两次 run 的差异来自哪里、主根因是什么。",
      "root_cause": "判型程序阈值不稳定",
      "cause": "分段的完整解释，用空行分段。说清现象→证据→推理→根因。",
      "evidence": [
        {"title": "差异区域定位", "text": "……"},
        {"title": "原始 reads 核验", "text": "……"}
      ],
      "recommendation": "可执行的建议，说明改什么/怎么验证；未改代码要写明。"
    }
  }
}
```

HTML 报告自动包含：背景与术语解释、总览表、每个案例的分型对比、逐区域计数表、核心的**参考序列 vs 代表 reads 逐碱基比对示意图**（带区域底纹、缺失/替换/插入配色、各 run 条数和“怎么看 / 本图要点”说明；缺少原始序列时退化为差异区域长度分布图），以及你填写的结论/证据/建议。若某个不一致位点没写分析，报告会显示“待补充人工结论”和自动线索，提醒不要漏案例。

### 第 6 步：交付前自查

- 报告里**每个** `length_consistent == no` 的位点都有独立章节和明确根因；没有漏项。
- 每句根因断言后都有证据（诊断计数或原始 reads 数字），不写“可能是程序问题”这类没有验证的猜测。
- 术语首次出现有日常语言解释；没有未经解释的缩写（EM、stutter、kernel、panel、相位等都要解释）。
- 数字能对上：`genotype` 等于各区域分型长度之和；表格里的 counts 合计与 `n_reads` 的关系交代清楚。
- HTML 是单个自包含文件，用浏览器直接打开即可，无外链依赖。
- 不修改原始结果目录里的 `calls.tsv`、`diagnostics_*.jsonl` 等只读产物；只新增分析文件和 HTML。
