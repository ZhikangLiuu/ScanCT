# 05_new_protein_label_trees/correlation_analysis/

## 目的

`05` 的树绝大多数节点分裂在 **RNA 基因**上。本分析**不改动这些树**,对每个**分裂节点**,把
它的**分裂变量 vs 其余所有变量**(protein + RNA)做相关,用来看**哪些 protein 与该分裂相关联**。

## 方法

- 对每个分裂节点,在**到达该节点的细胞**上算「分裂变量 ↔ 其余每个变量」的相关,按 **|Spearman|** 排序。
- 节点细胞集由 `nod_infor.txt` 终端节点号 + GUIDE 二叉编号(节点 n 的子节点 2n/2n+1)重建。
  **根节点(id=1)= 全部细胞 → 根节点列表即全局相关。**
- 输出两份互补的表:
  1. `top30_correlations.csv` —— 该分裂相关性最高的 **30 个变量**(含 RNA 和 protein)。
  2. `protein_ranked.csv` —— 该分裂下**每一个 protein** 的相关值 + 它在**所有变量中的名次**
     (`rank_among_all`)+ 是否进了 top30。

## ⚠️ 两个必须知道的事实(否则会读错)

1. **「protein 没进 top30」≠「protein 与分裂不相关」。** RNA 分裂的 top30 几乎被其它 RNA 基因占满
   ——因为 RNA 基因之间共享 ~29% 的同时为零结构,Spearman 被抬高。protein 常常**确实相关**
   (|spearman| 约 0.5–0.6),只是排在第 31 名开外被 top30 截断了。**要看 protein,请用
   `protein_ranked.csv`(给出真实相关值和全局名次),不要只看 top30。**

2. **`r_partition` 不能区分 protein。** 它衡量「变量能否复现左/右划分」,但 GUIDE 的分裂常极不平衡
   (如 4997/382),这会把**所有变量**(包括排第一的 RNA)的点二列相关都压到 ~0。所以
   `r_partition` 低不是 protein 的特性,**别用它来论证 protein 不行**;仅作参考列保留。

> 结论的正确表述:「与该分裂相关联的 protein 及其相关强度/名次」。相关性本身**不能**判定
> protein 与这些 RNA 基因在生物学上是否冗余或互补——那是另一个问题。

## 代码

- `01_split_correlations.py` —— 在 **delta**(`tree_input.csv`)上算相关。
  ```bash
  /path/to 05_new_protein_label_trees/correlation_analysis/01_split_correlations.py
  ```
- `02_split_correlations_raw.py` —— 在 **pre-delta 原始数据**(`04_process_protein/combined.parquet`,
  protein=±1、RNA=原始表达)上算相关;输出同名加 `_raw` 后缀。需要 `LD_PRELOAD`(pyarrow):
  ```bash
  LD_PRELOAD=/path/to/conda/pkgs/libstdcxx-14.2.0-hc0a3c3a_1/lib/libstdc++.so.6 \
  /path/to 05_new_protein_label_trees/correlation_analysis/02_split_correlations_raw.py
  ```
  原始数据没有 cell_id,脚本复现 `05` 的细胞顺序并**自检**(用原始值重算 delta 与 `tree_input.csv`
  比对,实测最大差 ~1e-15,对齐正确)。
- `03_within_patient_correlations.py` —— **患者内(within-patient)相关**:在每个分裂的细胞里先按
  患者中心化(减去该患者均值)再相关,等价于控制了 patient 的偏相关。输出加 `_wp` 后缀。需 `LD_PRELOAD`。

### 三种方法的结论(within-patient 是裁判)

| 方法 | RNA 分裂 best-protein \|spearman\| 中位 | 最大 | 名次(中位) |
|---|---|---|---|
| delta(01) | 0.40 | 0.80 | #103 |
| raw(02)   | 0.06 | 0.26 | #21 |
| **within-patient(03)** | **0.40** | 0.75 | #116 |

**裁判结论:within-patient ≈ delta(中位 0.40),而 raw(0.06)是被「跨患者平均」稀释的低估值。**
即:控制患者身份后,**每个 RNA 分裂处确实存在与之真实共变的 protein(典型 ~0.4,可达 ~0.75)**;
raw 的 0.06 把这种真实的患者内共变冲淡了。**所以「raw 更可信、protein 基本不相关」是错的**(本目录
早期版本曾这么写,现更正)。

**但有两条硬约束,不能过度解读:**
1. **单个 delta 值不可信**:同一 `rna_IGHM` 节点,`prot_CD11C` 在 delta 里 −0.61,但 within-patient
   只有 **+0.16**(名次 24→624)——delta 把这一对的强度和**符号**都搞错了。delta 在「中位强度」上
   碰巧接近真值,但**逐对**不可靠(它按 T1 参考均值中心化,并非按节点细胞中心化)。
2. **强相关 ≠ 与恢复分裂相关,也 ≠ 复现该分裂**:within-patient 控制了患者,但**没控制细胞亚型/状态**;
   一个 protein 和一个 RNA 若都标记同一小亚群,就会出现 ~0.4 的患者内相关,却与恢复无关。
   `r_partition` 始终 ~0,说明这些 protein **复现不了**该 RNA 分裂。强相关只能说「细胞层面真实共变,
   且很可能由细胞状态驱动」。
3. **小节点警惕**:极端值要看 `n_eff_patients`(贡献患者数)。RNA 分裂的命中中位 24 个患者(可信);
   但如 `prot` 分裂节点 `CD64=0.81` 仅 2 个患者 → 假象,应排除。

**对你最初思路的最终回答**:用相关性**可以**找到与各 RNA 分裂真实共变的 protein,但**必须用
within-patient**(同时避开 raw 的稀释和 delta 的逐对失真);且这种关联是「共变/同状态」,
不等于「该 protein 驱动恢复」。

## 输出(`results/`)

```
results/
  {within_g1,between}/{CD4T,CD8T,Monocytes,Bcells,AllT}/
    split_nodes.csv         # node_id, split_var, split_type, threshold, n_cells, n_left, n_right
    top30_correlations.csv  # 每分裂 top-30 变量:rank_among_all, variable, var_type, is_protein, 3 个相关
    protein_ranked.csv      # 每分裂的全部 protein:rank_among_all, spearman/pearson, in_top30
  summary_best_protein_per_split.csv  # 每个分裂一行:best_protein + 它的全局名次 + |spearman|
  summary_protein_hits.csv            # protein 按「作为某分裂 best_protein 的次数」排序
```

## 怎么读

1. 「这个 RNA 分裂最相关的 protein 是谁、多强、排第几」→ `summary_best_protein_per_split.csv`
   或该树 `protein_ranked.csv`(按 node 看第一行)。
2. 「top30 里到底有没有 protein」→ `top30_correlations.csv` 里 `is_protein==True` 的行(通常很少)。
3. 「哪些 protein 反复成为分裂的最强关联」→ `summary_protein_hits.csv`。
