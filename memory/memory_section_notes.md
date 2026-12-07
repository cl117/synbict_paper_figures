# Figure 2 的内存行 + 正文怎么写

**数据已实测,不再是占位。** 2026-12-06 跑的,机器:20 核 / 31 GB。

| 文件 | 作用 |
|---|---|
| `figure_memory_row.png` / `.pdf` | 三个 panel,接在现有 panel h 下面 |
| `plot_memory_row.py` | 画图:`python plot_memory_row.py loading.json annotation.json` |
| `loading.json` / `annotation.json` | 实测数据 |
| `make_library.py` | 造不同大小的库 |
| `bench_loading.py` / `bench_annotation.py` | 两个基准 |
| `measure_representation_sizes.py` | XML / SQLite / pySBOL2 / trie 各占多少 |

---

## 术语

| | 定义 |
|---|---|
| **SYNBICT 1** | `master` 分支。单文件 1832 行,匹配只有 FlashText(`KeywordProcessor`),整个库用 pySBOL2 读进内存并在其上建 trie。没有 pandas。 |
| **SYNBICT 2** | `part-store` 分支。BWA / Minimap2 / BLASTN / Prokka。库用 `-bi` 一次性建成磁盘上的 part store。没有 FlashText,没有 pandas。 |

论文里版本名要统一:仓库 PDF 写 "SYNBICT 2.0",Word 稿写 "SYNBICT2",这里写
"SYNBICT 2" —— **挑一个**。

---

## 实验怎么做的

真实的 jet library 只有 133 个 part(`example/jet_libs/` 两个 CIDAR MoClo 文件)。
要测到 10 万,用 `make_library.py` 把这 133 个真实 part 复制到目标数量:每个副本有
独立的 URI 和 displayId,序列按 1%(至少 3 个碱基)随机替换,使每个 part 成为不同的
序列 —— 真实的 10 万 part 库就是 10 万条不同序列。**不加突变的话 FlashText 会把相同
keyword 去重,反而低估 SYNBICT 1 的内存,对它不公平。**

**改 URI 有两个坑,踩了不会报错,只会悄悄把库缩回原样**(2026-12-06 第一版就踩了,
所有 ≥300 part 的数字都废了,见下面"已作废的测量"):

1. SBOL2 的 URI 以版本号结尾(`.../PSal_u45_M/1`)。后缀加在整条 URI 末尾会落到版本
   段上(`.../PSal_u45_M/1_r1`),所有副本的 `persistentIdentity` 还是同一个,pySBOL2
   当成同一个 part 的多个版本 → 1000 个 CD 只产出 133 个 feature。后缀必须加在
   persistentIdentity 上:`.../PSal_u45_M_r1/1`。
2. 只能改库自己命名空间里的 URI。`sbol:type` / `sbol:role` 指向本体
   (`http://www.biopax.org/...#DnaRegion`),给它们加后缀会让每个 part 变成无法识别的
   类型。

验证办法:`FeatureLibrary` 产出的 feature 数必须等于目标 part 数,总碱基数必须随之
增长。两个数对不上就是踩了坑。

**这个合成库是 SYNBICT 1 的"最好情况",正文必须说清**:每个 part 的 sequence 引用都
是精确 URI、每个 part 只挂一条 Sequence、复合件的 components 很少。这三项都直接乘进
下面那个二次成本的常数里。实测把 sequence 引用改成 persistent identity(合法 SBOL,
真实库里很常见),1000 part 的 `FeatureLibrary` 从 0.82 s 变成 3.14 s,**慢 3.8 倍**。

正文里这么写:

> Libraries of 10^2 to 10^5 parts were constructed by replicating the 133 parts
> of the CIDAR MoClo collections, giving each replicate a distinct identity and
> introducing substitutions at 1% of positions so that every part carried a
> distinct sequence.

每个阶段跑在独立进程里,峰值内存取 `/usr/bin/time -v` 的 Maximum resident set size,
loading 的数字已减去该阶段自身的 import 开销。

---

## 图:三个 panel

| panel | 画什么 |
|---|---|
| **i** | 每个进程的 loading **时间** vs 库大小(10²–10⁵ parts) |
| **j** | 每个进程的 loading **内存** vs 库大小 |
| **k** | 每质粒注释峰值内存,按工具分(10,000-part 库,8 个 cello 质粒) |

`-bi` 建库是一次性的,**不画进去** —— 和"每个进程都要付"的那条线不是一回事,放一起
会让人以为 SYNBICT 2 每次都要建库。建库成本写进正文。

panel k 用柱状图(均值)加散点(8 个质粒),不用箱线图 —— 质粒之间内存几乎不变,
箱线图会退化成一条线。

---

## 为什么 SYNBICT 1 的加载是二次的(机制,可直接写进正文)

把 v1 的加载拆成三段(1000 → 3000 part):

| 阶段 | 300 | 1,000 | 3,000 | 增长 |
|---|---|---|---|---|
| `load_sbol`(pySBOL2 解析) | 0.36 s | 1.26 s | 4.08 s | 线性 |
| `FeatureLibrary` | 0.08 s | 0.80 s | **6.99 s** | **二次** |
| `FeatureAnnotater`(建 trie) | 0.12 s | 0.82 s | 2.94 s | 线性(O(总碱基)) |

二次项在 `FeatureLibrary`,根因在 pySBOL2:

- master 的 `FeatureLibrary.get_DNA_sequences` 对每个 ComponentDefinition 调
  `doc.getSequence(seq_URI)`。
- `Document.getSequence` → `self.sequences.get(uri)` → `OwnedObject.get_uri`,它的第一步
  是 `for obj in object_store: if id == obj.identity` —— **线性扫描文档里所有 Sequence**。
- 于是整体是 Θ(parts × sequences)。3,000 part 约 450 万次比较 ≈ 7 s;30,000 part 约
  4.5 亿次 ≈ 700 s,和实测的 761 s 对得上。
- URI 不精确匹配时更糟:`get_uri` 会继续走 `find_persistent_identity` → `find_resource`,
  每个 part 都掉进慢路径(实测 3.8 倍)。

SYNBICT 2 的 store 把这一步换成 `cds_id` / `identity` 上的索引查询,是 O(1)。**这是
"为什么要有 part store"最硬的一条论据,比单纯报内存数字有说服力。**

正文可以这么写:

> SYNBICT 1 resolves each part's sequence through pySBOL2, which searches the
> document's sequence list linearly, making library loading quadratic in library
> size: 0.8 s at 10^3 parts, 7.0 s at 3x10^3, and 762 s at 3x10^4. The part
> store replaces that search with an indexed lookup.

---

## 已作废的测量(别再引用)

- **2026-12-06 第一版的全部 loading 数字**(曾记作 10 万 part = 144.91 s / 4,233 MB):
  生成器踩了上面那个版本号坑,`FeatureLibrary` 在任何库大小下都只产出 133 个 feature,
  trie 从没超过 133 个 part。SYNBICT 1 在 ≥300 part 的时间和内存全部偏低。
- **第一版的 annotation 数字**(SYNBICT 1 = 15.90 s / 495 MB):用的是同一个坏掉的
  10,000-part 库,SYNBICT 1 实际只拿到 133 个 part。**必须重跑。**

---

## 实测数据(2026-12-06,真 jet library,20 核 / 31 GB)

### 库本身

`example/jet_libs/` 10 个文件,31.0 MB XML,7,616 个 ComponentDefinition、
7,314 个 Sequence。`FeatureLibrary` 只保留 DNA 类型的,得到 **4,889 个 feature /
2.39 Mb**。那 2,727 个非 DNA 的 CD pySBOL2 照样解析并驻留,但注释一个都用不上。

### 按发布形态加载(10 个文件一起,SYNBICT 1)

| 阶段 | 时间 | 累计内存 |
|---|---|---|
| `load_sbol` | 24.6 s | 581 MB |
| `FeatureLibrary` | 19.2 s | 587 MB |
| `FeatureAnnotater`(建 trie) | 3.1 s | 1,438 MB |
| **合计** | **46.8 s** | **1.44 GB** |

**这是正文该用的头条数字** —— 用户真实付的代价。下面 sweep 里 4,889 那一行是
28.6 s / 1,092 MB,差的就是那些非 DNA 对象;两个数回答不同问题,别混用。

### Loading sweep

真 part 子集(`subset_library.py`,跨所有 collection 按种子抽样):

| parts | XML MB | S1 加载 | S1 内存 | `-bi` | `-bi` 内存 | 打开 store |
|---|---|---|---|---|---|---|
| 100 | 0.3 | 0.19 s | 28 MB | 0.03 s | 3.7 MB | 1.1 ms / 1.1 MB |
| 300 | 0.8 | 0.62 s | 69 MB | 0.08 s | 5.9 MB | 1.1 ms / 1.1 MB |
| 1,000 | 2.7 | 2.81 s | 229 MB | 0.25 s | 8.6 MB | 1.1 ms / 1.1 MB |
| 3,000 | 8.2 | 13.19 s | 674 MB | 0.75 s | 12.3 MB | 1.1 ms / 1.1 MB |
| **4,889(上限)** | 13.4 | **28.64 s** | **1,092 MB** | **1.22 s** | **15.2 MB** | **2.1 ms / 1.2 MB** |

复制库(`make_library.py`),用来把趋势延到真库规模之外:

| parts | S1 加载 | S1 内存 | `-bi` | `-bi` 内存 |
|---|---|---|---|---|
| 3,000 | 12.59 s | 662 MB | 0.61 s | 13.6 MB |
| 10,000 | 95.75 s | 2,197 MB | 2.26 s | 29.6 MB |
| **30,000** | **761.55 s** | **6,572 MB** | **7.81 s** | **74.4 MB** |

**两条序列在重叠处几乎重合**(3,000 parts:13.19 s / 674 MB 真 vs 12.59 s / 662 MB
复制),所以把复制库那条线当趋势读是站得住的。

> 我一度写过"复制库系统性偏袒 SYNBICT 1,不能混画"。**这个说法被真库的数推翻了**,
> 已改。当时的根据是 persistent-identity 慢路径(3.8 倍),但真库里 part 的 sequence
> 引用本来就是精确 URI,所以那条慢路径根本没触发。

10 万 part 没有实测:外推约 1.9 小时 / 22 GB,超出这台机器(31 GB),跑到 3,000 s
上限仍未完成。这个"装不下"本身可以写进正文。

### 注释(4,889 个真 part,8 个 cello 质粒,每次独立进程)

| | 工具 | 模式 | 时间 | 峰值内存 |
|---|---|---|---|---|
| SYNBICT 1 | FlashText | exact | **30.67 s** | **1,161.7 MB** |
| SYNBICT 2 | Minimap2 | exact / similar | 1.55 / 1.75 s | 85.5 / 88.5 MB |
| SYNBICT 2 | BWA | exact / similar | 1.32 / 1.65 s | 85.6 / 88.3 MB |
| SYNBICT 2 | BLASTN | exact / similar | 1.37 / 1.77 s | 84.7 / 88.1 MB |
| SYNBICT 2 | Prokka | exact / similar | 2.04 / 2.10 s | 78.4 / 77.8 MB |

每质粒**快 15–23 倍,省 13–15 倍内存**。SYNBICT 1 的 1,162 MB 基本就是常驻的库;
SYNBICT 2 的 78–89 MB 由 aligner 索引和读回来的少量 part 决定。Prokka 内存最低
(它不用 DNA aligner 索引),时间比 DNA aligner 略高。

**两个 `-bi` 数字别搞混**:`PartStore.build` 单独是 1.22 s / 15.2 MB;CLI 的 `-bi`
还要建 bwa / blast / minimap2 三个索引,是 **2.36 s / 88 MB**。正文引用后者。

### 表示形式的大小(`measure_representation_sizes.py`)

cello + md5 + CIDAR,504 个 ComponentDefinition,已扣除 `import sbol2` 固定的 29 MB:

| 表示形式 | 大小 | 相对 XML |
|---|---|---|
| 库 XML(磁盘) | 2.04 MB | 1x |
| SQLite part store(磁盘) | 1.25 MB | **0.61x** |
| pySBOL2 对象(内存) | 37.4 MB | **18.4x**(76 kB/CD) |
| FlashText trie | +14.9 MB | 95 字节/碱基 |

单独跑 cello(146 CD)得到 19.3x,两者一致,**和 README 的 "~18x" 对得上**。

**store 比 XML 还小**的两个原因都核实过:(1) 只存注释要用的对象 —— cello 库 374 个
顶层对象里只留 266 个(146 CD + 120 Sequence),扔掉 58 个 ModuleDefinition、47 个
Attachment、Collection/Activity/Agent;(2) 扔掉元素间缩进空白,占文件 11%。

### 关于"要 10 分钟"的说法(已澄清)

最初记得这段加载在 notebook 里要 10 分钟。重测后不成立:

| 跑法 | 时间 |
|---|---|
| master,脚本 | 46.8 s |
| SYNBICT2,脚本 | 49.1 s |
| SYNBICT2,notebook 里实跑 | **49.8 s** |

三者一致。排除过的变量:库内容(同样 10 个文件 / 7,616 CD / 4,889 features)、
代码分支、`validate`(只在 `write()` 触发,不影响加载)、`sbol_typed_uris`
(1.48 vs 1.55 s)、DEBUG 日志(慢 16%)。**正文用 ~47 s / 1.44 GB。**

---

## 正文草稿(英文,可直接粘)

### 1. 结果:loading(**最重要的一段**)

**论点要立准。** SYNBICT 1 的 `-t` 接受多个 target,库在循环之前只加载一次
(master `sequences_to_features.py:1733`),所以**批处理时它能把加载摊销掉**。
"每个质粒都要重新加载"是错的,这么写会被审稿人抓。成立的是:常驻内存 + 跨进程不持久。

> Preparing the feature library is the cost SYNBICT 1 cannot shed. A process
> parses the library into pySBOL2 objects and builds a FlashText trie over every
> part sequence before examining a single base of any target. On the jet
> libraries -- 7,616 ComponentDefinitions, of which 4,889 carry DNA, in 31 MB of
> SBOL -- that preparation took 46.8 s and 1.44 GB. It is also superlinear in
> library size, because pySBOL2 resolves each part's sequence by searching the
> document's sequence list: 0.6 s at 300 parts, 13.2 s at 3,000, 28.6 s at 4,889
> (Figure 2i,j), and 762 s and 6.6 GB at 30,000 parts in a library built by
> replicating real parts to that size. SYNBICT 1 can amortise this over targets
> passed to one invocation, but the structures stay resident for that
> invocation's lifetime and nothing survives it, so a server answering requests,
> or a user returning the next day, pays again.
>
> SYNBICT 2 compiles the library once into an on-disk part store. For the jet
> libraries that one-time step took 2.4 s and 88 MB, including the BWA, BLAST and
> Minimap2 indexes -- already 20x faster and 16x smaller than a single SYNBICT 1
> load -- and every later process opens the store in 2.1 ms using 1.2 MB. That
> cost did not change across the full range of library sizes (Figure 2i,j),
> because parts are read back on demand rather than instantiated up front.

### 2. 结果:注释时的峰值内存

> Against the 4,889 parts of the jet libraries, annotating a plasmid took 30.7 s
> and 1,162 MB in SYNBICT 1 and 1.3-2.1 s and 78-89 MB in SYNBICT 2, with no
> appreciable difference between BWA, Minimap2, BLASTN and Prokka or between
> exact and similar mode (Figure 2k; n = 8 plasmids). SYNBICT 1's figure is set
> by the resident library rather than by the plasmid; SYNBICT 2's is set by the
> aligner index and the parts read back from the store, and Prokka, which uses no
> DNA index, is the lowest of the four.

### 3. 方法:part store

> SYNBICT 2 compiles a feature library into an SQLite part store with the `-bi`
> flag. The library XML is streamed with lxml one top-level element at a time, so
> the whole document is never resident; each ComponentDefinition is stored with
> its sequence, its roles, and the SBOL fragment needed to reconstruct it.
> Annotation (`-ps`) then queries the store for the parts an aligner reported
> instead of loading the library. The store holds only what annotation reads --
> for one library, 266 of 374 top-level objects, dropping ModuleDefinitions,
> Attachments and provenance -- and is 0.61x the size of the XML it was built
> from, against 18.4x for the same library as pySBOL2 objects in memory. The
> store also carries the translated CDS sequences used as Prokka's protein
> database and the map from Prokka's protein identifiers back to library parts.

### 4. 方法:为什么去掉 FlashText

> FlashText performed exact string matching over the library and was the only
> matching method in SYNBICT 1. Its trie cost 95 bytes per library base on top of
> the pySBOL2 objects, and the aligners in exact mode cover the same queries:
> BLASTN in exact mode annotated at least as many features as FlashText on [94]%
> of plasmids and more on [5]% (Figure 2d). FlashText was therefore removed.

百分比从现有 panel d 拿,别重算。

---

## 写之前必须先处理的几件事

1. **Prokka 的坐标曾经差 1。** 已修(commit `853e537`)。修复前 Prokka 注释起点右移
   1 bp、长度短 1 bp,而且因为切出的序列对不上库里的 part,**本该精确匹配的会被写成
   `_v1` variant**。**现有 Figure 2 的 f/g/h 用的是修复前的数据,必须重跑。**

2. **panel k 的 Prokka 已补上。** 2026-12-06 实测,4 个工具齐全。Prokka 在 `-ps` 下
   不建 `FeatureExtractor`、蛋白库在 `-bi` 时就写好了,所以和三个 DNA aligner 是公平
   对比。

3. **新旧结果的差异来自种子长度,不是 part store。** `afb0a0b` 用 `-k 11` / blastn
   默认 word_size;现在是 `-k 9` / word_size 9。实测 `-k 9` 多找到短 part,只增不减。
   1166 质粒逐元件对比:

   | 模式 | 旧 | 新 | |
   |---|---|---|---|
   | blast_exact / blast_similar | 2958 / 8206 | 2958 / 8206 | 完全一致 |
   | bwa_exact | 2949 | 2949 | 完全一致 |
   | bwa_similar | 7556 | 7703 | +147 |
   | minimap2_exact | 2944 | 2895 | **−49** |
   | minimap2_similar | 7110 | 8069 | +959 |

   BLAST 不受影响(word_size 9 ≡ 11),bwa_exact 也不受影响(exact 过滤掉了多出的
   候选)。**minimap2_exact 少 49 个尚未解释** —— 怀疑 `-N 200` 的次优比对上限被挤爆,
   需要验证。方法部分要写清最终用的种子长度。

4. **并发安全已修**(commit `6e25c31`)。以前 bwa 和 minimap2 共用写死的
   `./aligned.sam`,并行跑会互相覆盖。**如果之前的基准是并行跑的,那批数据不可信。**

5. **part store 没有过期检测。** 库改了而忘了重跑 `-bi`,会静默用旧索引,不报错。
   README 和方法部分应提一句,或者干脆加上检查。

6. **`time` 字段的单位要确认。** 现有 JSON 里中位数 blast_exact 176.69、
   bwa_similar 550.75;若是秒则不合理(本次实测 BLASTN 每质粒 1.37 s),**应该是毫秒**。

7. **exact 模式下有 4% 的注释区间完全重叠**(`CamR_u32_Promoter` 34 次、`B0015` 与
   `Bba_B0015` 各 16 次)。库里同一条序列挂了两个名字,属库的性质不是 bug,补充材料
   提一句。

8. **`-m/--min_target_length` 曾经完全失效。** 已修(commit `ad26f00`)。调用处把
   `min_feature_length` 传到了 `annotate()` 的 `min_target_length` 位置上,所以短于
   `-m` 的 target 照样被注释。master 传的是对的,是 part-store 重写时串位。
   `test_bundle` 里 136 个 target 没有一个短于 1000 bp,**所以已有基准不受影响**。

9. **"Failed to annotate" 警告曾经每次都打。** 已修(commit `358db2f`)。判断用的
   `target_library.get_non_updated_indices()` 永远返回全部,因为标记更新的那行在重写时
   被注释掉了。**任何靠 grep 这条警告判断失败的脚本都会得到反的结论** —— 如果以前的
   基准这么做过,那批"失败率"数据要重算。

10. **生成器的 URI 坑。** 见上面"实验怎么做的"。复制 part 时后缀必须加在
    persistentIdentity 上而不是整条 URI 末尾,且不能碰本体 URI。验证办法:
    `FeatureLibrary` 的 feature 数必须等于目标 part 数。

11. **真库的非 DNA 对象占了 36% 的 CD**(7,616 里 2,727 个)。pySBOL2 全部解析并驻留,
    `FeatureLibrary` 一个都不用。这是"按发布形态加载 46.8 s"和"加载 4,889 个 DNA part
    28.6 s"差距的来源,补充材料可以提一句。

12. **`-v/--validate` 会把文档发到外部网站。** pySBOL2 的 `Document.write()` 在
    `validate=True` 时调用在线校验器,默认 `validator_url =
    https://validator.sbolstandard.org/validate/`,也就是把整个输出文档 POST 出去。
    CLI 默认 `validate=False`(`store_true`),所有基准都没触发;但 notebook 里手写
    `Config.setOption('validate', True)` 就会触发。两点影响:(a) 任何开了 `-v` 的计时
    都是网络时间,不可比;(b) 处理未发表数据的用户应该知道这件事,README 值得提一句。
