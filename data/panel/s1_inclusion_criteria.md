# H1b-S1 扩容面板：纳入判据（冻结版）

**冻结时间**：2026-11-09，在任何序列取入面板之前写定并公布。
**性质**：本文件只规定查询面板的构建、分类与冻结。不检索、不建库、不动零模型、不碰手稿。面板一经冻结，后续检索阶段不得增删；判据公布后冻结，执行中不得放宽。

---

## 1. 数据来源与版本锁定

| 资源 | 版本 | 固定内容 | 校验 |
|---|---|---|---|
| CARD | 4.0.2（broadstreet-v4.0.2.tar.bz2，官方下载页） | `protein_fasta_protein_homolog_model.fasta`（6,059 条记录）、`aro_index.tsv`、`card.json`、`PMID.tsv` | 内部 `_version` = 4.0.2 已核验 |
| ResFinder | 2.6.0（resfinder_db commit `eecf0aa207594fe6d51badf808473de62b28cb06`） | `all.fsa`（3,212 条记录）、`VERSION` 文件原值 2.6.0 |  tarball 827,600 字节，与 H1b 第三步原始获取字节数一致 |

家族词表只使用 CARD 原始 `AMR Gene Family` 完整字段值；名称层只使用 CARD 原始 `ARO Name` 与 ResFinder 原始 header 基因 token。ResFinder 无家族字段，不为面板新立家族。

## 2. 三条纳入判据（逐条可核查，与 Ebmeyer 对称）

**C1 临床相关的抗性决定因子。**
可执行定义：该 CARD AMR Gene Family 满足 (i) 至少一名成员收录于 CARD 4.0.2 protein homolog model（即抗性由基因产物存在赋予，而非由突变、过表达或敲除赋予——仅以 variant / overexpression / knockout / rRNA variant 模型存在的条目不满足）；(ii) 至少一名成员标注至少一个抗生素类 Drug Class。CARD 4.0.2 的 39 个 Drug Class 值中，唯一非抗生素类别为 "disinfecting agents and antiseptics"；仅标注该类别而无任何抗生素类别标注的家族不满足 C1。"antibiotic without defined classification" 计为抗生素类别。

**C2 有已发表的可移动性证据。**
可采纳的证据类型（逐族记录类型与出处）：(a) 位于可移动遗传元件上（整合子、转座子、插入序列、整合接合元件等）；(b) 质粒携带；(c) 水平转移的直接证据。按以下固定顺序取证，找到即止，全部记录：
- **E1**：家族至少一名成员（经第 4 节名称映射）收录于 ResFinder 2.6.0。ResFinder 库按收录原则只收水平获得的耐药基因，成员资格即构成库级出版证据；证据类型记 (c)，出处记 ResFinder 2.6.0 条目及该库收录原则的出版文献（DOI 逐条核验后记录）。
- **E2**：CARD 为该家族成员 ARO 条目策划的出版物（PMID.tsv），其标题或摘要明确记载该家族的可移动性（(a)/(b)/(c) 任一）；逐族人工核验后记录 DOI。
- **E3**：针对家族的定向文献检索，记录 DOI。
三条途径均无者，C2 不满足。内在抗性、外排泵、染色体决定簇预期在此条被排除。

**C3 成员序列可得。**
家族在 CARD 4.0.2 protein homolog model fasta 或 ResFinder 2.6.0 `all.fsa` 中至少有一条成员序列。逐族记录两库各自的记录数；合计少于 3 条的家族单独标注（low_record 标记，不排除，供检索阶段决定是否单列）。

**判定规则**：C1、C2、C3 全满足方可纳入面板。只满足部分的家族单列，注明缺哪条。不以"常被提及"或"临床重要"等印象性理由纳入任何一族。

## 3. 既有 34 族的处理

既有 34 族（Ebmeyer 37 组中实际检索的 34 组）全部保留，`original_set = True`，与新增族在逐族表中区分。原始集不重新评判去留，但按同一判据回溯标注其 C1/C2/C3 满足情况，用于说明两集的可比性。原始集族名（Ebmeyer 组名）与 CARD 家族的对应沿用 03_H1b_stage1_name_mapping_v2 的冻结映射。

## 4. 名称映射规则（ResFinder → CARD 家族）

ResFinder header 形如 `{gene_token}_{variant}_{Accession}`；取第一个下划线前的完整段为基因 token。token 经 casefold 与撇号字形归一（与既有冻结规则 `whole_value_equality_after_casefold_and_apostrophe_typography_only` 一致）后，与 CARD PHM 成员的 `ARO Name` 全值相等即匹配；另设一条对称归一：去除 token 前导 `bla` 前缀后再做一次全值匹配（ResFinder 对 β-内酰胺酶基因加 bla 前缀，CARD 蛋白条目无此前缀）。逐条记录匹配所用规则。不做部分匹配、不做变体扩展、不做跨族递归扩展。匹配上的 ResFinder 记录计入该家族的 C3 记录数与 C2-E1 证据；未匹配的 ResFinder 记录不进入任何家族，也不新立家族。

## 5. 分类学归属标注

逐族沿用既有冻结方法（与第 11 条预登记一致，不另立）：
1. 取家族全部 CARD PHM 成员记录 header 尾部的 `[organism]` 字段；
2. organism → 属名 token：取首词；前缀为 mixed culture bacterium / uncultured bacterium / uncultured / candidate / Candidatus 者不取；首字母须大写；
3. 属名 → GTDB 门（D1a_v1.0 genomes.parquet 的 gtdb_genus→gtdb_phylum 字典）；
4. 固定革兰规则：Pseudomonadota、Bacteroidota、Spirochaetota、Chlamydiota、Campylobacterota、Verrucomicrobiota、Planctomycetota、Acidobacteriota、Aquificota、Deinococcota、Fusobacteriota、Nitrospirota、Thermotogota、Synergistota、Elusimicrobiota → gram_negative；Bacillota、Actinomycetota、Mycoplasmatota、Clostridia → gram_positive；其余 → other_ambiguous；
5. 家族标签：可分类记录数 < 3 → undetermined；≥ 70% 为 gram_negative → gram_negative_associated；≥ 70% 为 gram_positive → gram_positive_associated；其余 → cross_lineage。

报出面板构成：gram_negative_associated / gram_positive_associated / cross_lineage / undetermined 各多少族、多少条查询序列。

## 6. 谱系平衡的预写定判读（在看到构成之前写定）

不得为凑平衡而对革兰阳性族放宽任一判据。判据对称是本设计的前提，平衡是结果不是目标。

- 若按对称判据圈定后面板仍以革兰阴性为主：这本身是比现有结论更强的发现——说明偏向不止存在于 Ebmeyer 的 37 族，而存在于整个可移动抗性基因目录。该情形下的写法：报为目录层面的构成偏向，并说明它对任何以 CARD 为基础的可移动 ARG 研究都成立。
- 若革兰阳性族数达到可做分层检验的规模（每层不少于 10 族）：S1 的跨谱系比较照原计划执行（主零模型为规模分层匹配版，仅努力加权版作平行参照——已登记）。

两种情形都不是失败，都有可发表的结论。

## 7. 逐族记录字段

`family`（CARD AMR Gene Family 完整值）、`C1`/`C2`/`C3` 满足情况、`evidence_type`（a/b/c）、`evidence_source`（DOI 或库条目）、`card_records`、`resfinder_records`、`total_records`、`low_record`（<3 标记）、`tax_label` 及其 `classifiable_records`/`gram_negative`/`gram_positive` 计数、`original_set`（是否属原始 34 族）、`notes`。

## 8. 冻结前结构检查披露

为使命名与判据可执行，冻结前仅检查了：CARD 4.0.2 包的文件清单与 card.json 字段名、aro_index.tsv 列名、PMID.tsv 列名、PHM fasta 记录数（6,059）与 header 格式、AMR Gene Family 词表大小（406 族）、Drug Class 词表（39 值）、ResFinder 2.6.0 的 VERSION 与 all.fsa 记录数（3,212）与 header 格式。未计算任何家族的判据满足情况，未取任何序列入面板。

## 9. 交付物与暂停点

交付：本判据全文、逐族表、面板构成统计、未纳入族及原因清单。交付后暂停，等待检索阶段授权。
