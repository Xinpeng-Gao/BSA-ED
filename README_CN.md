# BSA-ED · 双混池欧氏距离分析 v1.0.0

[English](README.md) · [模拟结果](examples/results) · [版本记录](CHANGELOG.md) · [MIT 许可证](LICENSE)

准备一份含两个混池的联合 VCF。下载并解压 [v1.0.0 源码包](https://github.com/Xinpeng-Gao/BSA-ED/archive/refs/tags/v1.0.0.zip)，在解压目录打开终端，使用 Python 3.9 或更新版本。脚本只用 Python 标准库，无需安装软件包、解压 VCF 或建立索引。Windows 可将下方的 `python` 换成 `py -3`，Linux 或 macOS 可换成 `python3`。

## 直接运行

若文件只有两个样本，按 VCF 样本列顺序设为 B0、B1。把文件名换成自己的即可。

```bash
python ed_bsa.py joint.vcf.gz -o ED_result
```

**建议先确认样本名。** 多于两个样本时必须指定两个混池。下面的 Low、High 请替换为 VCF 表头的实际名称，区分大小写。B0 为低值池，B1 为高值池。互换顺序只改变有符号差值方向，不改变 ED、ED⁴ 或候选区间。

```bash
python ed_bsa.py joint.vcf.gz --list-samples
python ed_bsa.py joint.vcf.gz --b0 Low --b1 High -o run01
```

如果 VCF 已做完位点硬过滤、SNP 簇和 GQ 过滤，使用下面的命令，避免对稀疏后的位点重新判断 SNP 簇。仍检查 FILTER、FT、GT、AD、MAC、频率与深度。

```bash
python ed_bsa.py filtered.vcf.gz --filtered --b0 Low --b1 High -o run02
```

每次使用新的输出目录。脚本拒绝覆盖已有目录。多个群体应分别运行，每次用一个群体的全基因组 VCF。运行完成后先打开 `ED4.svg` 和 `intervals.tsv`，再看 `thresholds.tsv` 和 `qc.tsv`。

### 试跑

```bash
python ed_bsa.py examples/example.vcf -o demo
```

示例为人工模拟的两个混池，480 条记录中保留 478 个 SNP，202 个窗口均合格。P99 有 3 个越线窗口、2 个候选区间。第一峰在 chr2 的 2,850,000 bp，峰窗平均 ED⁴ 约为 0.987285。示例只用于检查程序能否运行。

![模拟数据的 ED⁴ 窗口均值，主峰位于 chr2](docs/ED4.svg)

## 选择 ED 幂次

默认使用 ED⁴。可通过 `--power` 选择 1、2、4 或 5。各模式均先对每个 SNP 的 ED 取幂，再求窗内算术均值。提高幂次会增加差异较大位点的权重。每次运行都按当前得分重新计算经验阈值。

```bash
python ed_bsa.py joint.vcf --power 5 --window 2000000 --step 50000 -o ed5_scan
python ed_bsa.py filtered.vcf.gz --filtered --power 2 --no-sites -o ed2_scan
```

| 参数 | 得分 | 窗口列名 | 峰值列名 | 定位图 |
|---|---|---|---|---|
| 1 | ED | ED_mean | peak_ED | ED.svg |
| 2 | ED² | ED2_mean | peak_ED2 | ED2.svg |
| 4（默认） | ED⁴ | ED4_mean | peak_ED4 | ED4.svg |
| 5 | ED⁵ | ED5_mean | peak_ED5 | ED5.svg |

下文以默认 ED⁴ 为例。逐位点表始终保留原始 ED，幂次为 1 时只输出一个 ED 列。

## VCF 准备

- 接受 .vcf、.vcf.gz 和 BGZF 压缩的 VCF。每条染色体的记录须放在一起，按 POS 递增排列。重复的 CHROM、POS、REF、ALT 组合会报错。使用已完成联合分型的变异 VCF。
- 每池需要 FORMAT/GT 和 FORMAT/AD。AD 两个整数依次为 REF、ALT 支持读数，例如 `GT:AD:GQ` 对应 `0/1:12,8:55`。该池 ALT 频率为 8/(12+8) = 0.40。只给 DP 或 INFO/AF 无法计算双池 ED。
- 默认扫描输入中出现的全部染色体。若含未定位序列或细胞器，建议显式限定范围。染色体名必须匹配 VCF。以下为玉米十条核染色体的示例。

```bash
python ed_bsa.py joint.vcf.gz --b0 Low --b1 High --chrom chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10 -o maize_ED
```

- 染色体长度来自 VCF 头的 `##contig=<ID=chr1,length=...>`。缺少长度时可加 `--fai genome.fa.fai`，也接受无表头的染色体名、长度两列文本。两处均无长度时以该染色体最后一条输入记录的 POS 为下限，运行日志会提示，末端可能少算窗口。完全没有记录的染色体不参与扫描。
- 若只输入局部片段，经验阈值仅描述该输入覆盖的合格窗口。切片边缘也可能缺少相邻 SNP，正式定位请用完整染色体数据。
- 默认按原始联合 VCF 处理。质量标签缺失时相应条件不判失败，缺失次数写入 run.json。若缺少大量质量注释，须核对上游流程再比较不同数据的结果。脚本仅分析 SNP，不包含 InDel 重计数、亲本定向、比对和变异调用。

## 从 VCF 到候选区间

1. **位点与样本质控。** FILTER 和两池 FT 仅接受 PASS 或点号，缺失 FT 视作点号。原始模式在 SNP 中剔除 QD < 2、ReadPosRankSum < −8、FS > 60、QUAL < 30 或 INFO/DP < 4 的记录。对第一轮留下的记录检查 4 bp 范围内至少 3 条 SNP 的簇，首尾坐标差小于 4 时剔除该簇。第二轮还剔除 QD < 4、MQ < 40 或任一池 GQ < 5 的记录。多等位 SNP 可参与簇判断，最终只用双等位 A/C/G/T SNP。
2. **混池计数。** 要求两池 GT 完整、AD 各有两个非负整数。两池合并后的 MAC = min(REF₀ + REF₁, ALT₀ + ALT₁)，要求 MAC ≥ 3。每池深度 D = REF + ALT，均须 ≥ 10。至少一池的 ALT/D 用 Python `.2f` 保留两位小数后 ≥ 0.30。后续计算使用原始比例。
3. **逐 SNP 计算。** 令 f₀、f₁ 分别为两池的 ALT/D，Δ = f₁ − f₀。双等位 SNP 的 ED = √[(f₁ − f₀)² + ((1 − f₁) − (1 − f₀))²] = √2 × |Δ|。因此 ED⁴ = 4 × Δ⁴。例如 f₀ = 0.20、f₁ = 0.70 时，ED ≈ 0.707107，ED⁴ = 0.25。
4. **滑窗。** 每条染色体从 1 bp 开始，窗长 1,000,000 bp，步长 50,000 bp，仅保留完整物理窗口。坐标为 1 基闭区间，中心向下取整。合格窗至少有 20 个 SNP，最大空档 ≤ 500,000 bp。空档取相邻 SNP 坐标差及首尾 SNP 与对应窗边距离的最大值。窗口得分为逐位点 ED⁴ 的算术平均，每个 SNP 等权。窗口内先求 ED 均值再取四次方会改变结果。
5. **经验阈值与峰。** 在本次运行所有合格窗口上统一取单侧 P95、P99，另列 P99.5 供对照。分位数用排序后从零开始的 (n−1)×q 位置线性插值。得分严格大于对应阈值才越线。相同染色体上起点相差一个步长的连续越线窗口合为一段，从首窗起点到末窗终点。越线中断则另起一段，即使两段有物理重叠也分开记录。峰位为段内最高分窗口中心，并列取最靠前者。按各阈值下的峰值降序排列。

相邻窗口有大量重叠，经验分位数用于筛选相对高值区间，不能解释为统计显著性、置信区间或因果证据。合格窗口很少或数值大量并列时，可能没有越线窗口。

## 输出文件

| 文件 | 内容 |
|---|---|
| ED4.svg | 可用浏览器打开的全基因组窗口均值图，虚线为 P95 和 P99 |
| intervals.tsv | 先按 level 选 P95 或 P99，再看 rank、chrom、start、end、peak_center 和 peak_ED4。peak_start、peak_end 为峰窗边界 |
| thresholds.tsv | 各阈值 cutoff、总窗数、合格窗数、越线窗数和候选区间数 |
| windows.tsv | 全部完整窗口、SNP 数、最大空档、合格标志、平均 Δ、平均绝对差、平均 ED⁴ 与各阈值越线标志。无效窗得分记 NA |
| sites.tsv.gz | 每个保留 SNP 的两池 REF/ALT 读数、频率、Δ、绝对差、ED 和 ED⁴ |
| chromosomes.tsv | 各染色体长度及来源、保留 SNP 数、完整窗数和合格窗数 |
| qc.tsv | 选定范围内的输入数 input、各类首次剔除数量、保留数 kept。范围外记录单列，计数为零的类别可能省略 |
| run.json | 版本、实际样本顺序、参数、质控统计、缺失注释计数、警告和运行状态 |

## 调整参数与排错

- 只需要窗口与峰区间时，加 `--no-sites` 可节省磁盘和压缩时间。结果仍含质控统计。
- 深度、MAC 和 ALT 频率门槛分别为 `--min-depth 10 --min-mac 3 --min-alt 0.30`。例如改为 15× 时加 `--min-depth 15`。
- 更换窗口可用 `--window 2000000 --step 50000 --min-snps 20`。未给 `--max-gap` 时按窗长的一半设置。参数以 bp 为单位。运行 `python ed_bsa.py --help` 可查看全部选项。
- 正常完成返回 0。无合格窗口时返回 2，保留质控、逐位点及窗口表，阈值和区间表仅有表头，不生成图。先检查样本、AD、染色体长度和标记密度。输入报错中途退出时不要使用部分输出，请修正后另指定目录重跑。


## 自动化测试

在仓库根目录运行 `python -m unittest discover -s tests -v`。测试只使用模拟数据，检查四种幂次、样本顺序、输入压缩、位点过滤、窗口边界、区间合并和异常输入。
