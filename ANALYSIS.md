# Analysis: Anchor-based vs Global-alignment for Mutation Detection

## 1. 方案对比

### 全局比对方案（alignment.py）

```
AB1 → find_best_match() → align_sequences() → find_differences() → find_variant_blocks() → translate
```

**问题：**

1. **Gap 位置不确定性** — PairwiseAligner 存在多个等价最优解，gap 可以放在不同位置
   ```
   ref:  TTAGAG
   sam:  CGTAAG
   ```
   可能产生 `[C insertion, T→G sub, G deletion]` 或完全不同的 gap 排列。
   同一个 AB1 读长，多次运行可能得到不同的突变列表。

2. **边缘伪影** — 全局比对将读长和窗口强制对齐，读长超出窗口时产生
   大量虚假插入/缺失，需要复杂的过滤逻辑（`filter_edge_blocks`）。

3. **计算开销** — PairwiseAligner O(n²) + 种子匹配 + 滑动窗口 + 岛吸收合并。

4. **信息冗余** — 输出每个碱基的差异列表，但定点突变实验只关心目标区域
   编码什么氨基酸。

### 锚定方案（target_region.py）

```
AB1 → find(左锚) → find(右锚) → slice(锚间区域) → translate()
```

**优势：**

1. **确定性** — 字符串精确查找，相同输入永远相同输出，不受 scoring matrix 影响。
2. **无伪影** — 只提取锚点之间的序列，不产生边缘比对问题。
3. **计算高效** — 字符串查找 O(n)，无需对齐矩阵。
4. **语义正确** — 锚点对应实验设计的保守区，中间区域对应突变区。

## 2. 为什么更适合定点突变库 / NNK 文库

### 实验设计特点

```
[载体骨架] --- [左锚保守区] --- [NNK-NNK-NNK] --- [右锚保守区] --- [载体骨架]
                                ↑
                          目标区域（固定长度）
```

- 左右锚点序列已知且高度保守
- 目标区域长度固定（1/2/3 codon）
- 测序方向固定
- 只需要知道目标区域编码什么氨基酸

### NNK 文库特异性

NNK = N=A/C/G/T, N=A/C/G/T, K=G/T → 32 种密码子 → 20 种氨基酸 + 1 终止

锚定方案可以直接：
1. 提取 NNK 区域
2. 翻译
3. 分类（终止密码子 → 无功能克隆，其他 → 对应氨基酸）

不关心"在哪里发生了替换/插入/缺失"——只关心"编码了什么氨基酸"。

### 全局比对在 NNK 场景下的弱点

对 NNK 饱和突变库中典型的 3bp/6bp 窗口：

- 全局比对可能将 9bp→6bp 的缺失解释为 3 个 1bp 缺失
- 产生大量"frameshift"判定（实际只是 indel）
- gap 放置会影响密码子边界，导致错误翻译

### 锚定方案在 NNK 场景下的优势

- 精确保留密码子边界（锚点定位后直接切）
- 长度变化 → 直接判定 insertion/deletion
- 3 的倍数检查 → 直接判定 frameshift
- 终止密码子检查 → 直接标记

## 3. 设计建议

```
推荐架构：

dna-analyze/
├── target_region.py    # 锚点方案（新，主力）
├── alignment.py        # 全局比对方案（保留，全基因组扫描场景）
├── ab1_parser.py       # AB1 解析（共用）
├── mutation_analysis.py # 保留用于单碱基分析
├── main.py             # CLI + REPL（两种方案共用）
└── tests/
    └── test_target_region.py
```

两种方案不互斥，各有用武之地：

| 场景 | 推荐方案 |
|------|----------|
| 定点突变验证 | `target_region.py` |
| NNK/NNS 文库筛选 | `target_region.py` |
| 饱和突变库 | `target_region.py` |
| 全基因组扫描 | `alignment.py` |
| 未知突变筛查 | `alignment.py` |
| 大片段插入/缺失检测 | `alignment.py`（variant_blocks） |

## 4. target_region.py 使用示例

```python
from target_region import analyze_mutation
from ab1_parser import parse_ab1

# 1. 解析 AB1
sample = parse_ab1("clone_A01.ab1")

# 2. 锚定分析（锚点序列来自实验设计）
result = analyze_mutation(
    sequence=sample["seq"],
    left_anchor="AATAAAAATAAGAAATTAGAAAAAAAAT",
    right_anchor="GAAGAGCCATTTGATGAG",
    reference_target="TTAGAAAAAAAATTCAACGAAATTAATCATAAACGTTCATTAGAGGGTCTGCCTATTATCACTCCAGATTTT",
)

# 3. 结果
print(result["target_dna"])          # 提取的目标 DNA
print(result["amino_acid_sequence"]) # 翻译的氨基酸
print(result["mutation_type"])       # wild_type/substitution/insertion/deletion
print(result["frameshift"])          # 是否移码
print(result["stop_codon"])          # 是否含终止密码子
```

## 5. 单元测试覆盖

45 个测试，覆盖：

- `_fuzzy_find`: 精确匹配、模糊匹配（1-2 错配）、边界条件
- `extract_target_region`: 基本提取、空目标、长目标、锚点缺失、模糊匹配
- `translate_target_region`: 翻译、移码检测、终止密码子检测、突变分类
- `analyze_mutation`: 端到端集成测试
- NNK 文库模拟: 11 种典型 NNK 密码子
- 边界测试: 长读长短目标、同聚物锚点、测序错误容错
