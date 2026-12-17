# ssrgt 快速上手

完整说明见 [input_output.md](input_output.md)，本文只保留最常用的用法和 `calls.tsv` 的解读。

## 1. 三步运行

**准备输入**

1. 引物表 `primers.csv`（3 列，正向和反向引物均按 5' → 3' 书写）：

   ```
   name,forward,reverse
   PG01,ACGTACGTACGTACGTACGT,TTGCAAGCTTGCAAGCTTGC
   ```

2. 按 barcode 拆分好的 FASTQ 文件，或只含 `.fastq` 文件的目录。

**运行**

```bash
ssrgt -p primers.csv -o out_dir barcode1.fastq barcode2.fastq
```

- `-o` 指定的目录必须不存在或为空；写入已有非空目录时加 `--force`。
- 输入也可以是目录：`ssrgt -p primers.csv -o out_dir /path/to/fastq_dir`。目录只扫描顶层 `.fastq` 文件，不递归；文件名去掉扩展名即 barcode / sample 名。

**看结果**

```
out_dir/
├── calls.tsv      # 每个 sample × primer 一行的分型结果（主要输出）
├── flanks.tsv     # SSR 两侧 flank 序列
├── amplicut/      # 按 barcode × primer 拆分后的 reads
└── primer_cluster/# reads 过滤报告与过滤后的 reads
```

日常使用只需看 `calls.tsv`。

## 2. 解读 `calls.tsv`

每行对应一个 `(sample, primer)`，固定 10 列：

| 列 | 含义 |
|---|---|
| `sample` | barcode（输入 FASTQ 文件名）。 |
| `primer` | 引物名。 |
| `genotype` | 基因型长度，单位 **bp**。纯合为单个长度（`90`）；杂合为升序 `a/b`（`84/90`）；无法判定为 `.`。 |
| `zygosity` | `hom`（纯合）/ `het`（杂合）/ `no_call`（无判定）。 |
| `coordinate` | 固定值 `ssr_region`，可忽略。 |
| `n_reads` | 该位点进入分型的 reads 数。为 `0` 表示没有可用 reads。 |
| `n_regions` | 检出的 SSR 区域数；`0` 表示没找到 SSR。 |
| `template_len` | 模板/insert 长度参考值（bp）。 |
| `phase_support` | 多区域杂合时，支持最佳定相组合的 reads 数；单区域或纯合时为 `0`。 |
| `region_summary` | 逐区域判读细节，见下。 |

### `region_summary` 怎么看

- 正常情况（每个区域一条，多个区域用 `;` 连接）：

  ```
  R0:84/90:het:unit=AG;R1:120:hom:unit=ATT
  ```

  - `R0`：第 0 个区域；
  - `84/90` / `120`：该区域的等位基因长度（bp）；
  - `het` / `hom`：该区域的合子性；
  - `unit=...`：重复单元序列（如 `AG`，多个不同单元用 `,` 连接）。

- 没找到 SSR（`n_regions=0`）时改用整条 read 长度判读：

  ```
  NO_SSR(whole):397:hom
  NO_SSR(whole):180/186:het
  NO_SSR(whole):.
  ```

- 找到了区域但都无法判读时：`genotype=.`、`zygosity=no_call`、`region_summary` 为空。

### 几条实用判断

- 先看 `n_reads`：`0` 或很少时结果不可靠。
- `no_call`（`genotype=.`）表示该位点证据不足或无法分型。
- `genotype` 是**长度（bp）**，不是重复拷贝数。
- 多区域且存在杂合时，`genotype` 是各区域定相合并后的单倍型总长度，可用 `region_summary` 查看每个区域的细节。

### 示例

```
sample  primer  genotype  zygosity  coordinate  n_reads  n_regions  template_len  phase_support  region_summary
A       P1      16        hom       ssr_region  7        1          99            0              R0:16:hom:unit=AG
A       P2      16/18     het       ssr_region  3        0          55            0              NO_SSR(whole):16/18:het
Z       P2      .         no_call   ssr_region  0        0                        0
```

解读：样本 A 的 P1 位点为纯合，SSR 区域长度 16 bp（AG 重复）；A 的 P2 未找到 SSR，按整条 read 长度判为杂合 16/18 bp；样本 Z 的 P2 没有任何 reads，因此无判定。
