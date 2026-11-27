# GTDB R232 代表基因组蛋白官方归档：访问路径与流式读取方法

供 G4-M 及项目内其他任务以与 H1b 相同的方式获取并流式读取官方蛋白归档。

## 官方来源（唯一权威副本）

- URL：`https://data.gtdb.ecogenomic.org/releases/release232/232.0/genomic_files_reps/gtdb_proteins_aa_reps_r232.tar.gz`
- 字节数：131,946,537,881（约 131.9 GB，gzip 压缩的 tar）
- 官方 MD5：`86de3eaaba22288ed6b6712b1c3fcac3`
- ETag / Last-Modified：见 `identity.json`

## 分段清单（本目录）

- `identity.json`：官方 URL、总字节数、官方 MD5、分段大小（4 GiB = 4,294,967,296 字节）。
- `segment-000000.json` … `segment-000030.json`：共 31 段；每段记录 index、起止字节、字节数、**分段 MD5**、下载耗时与完成时间。
- 分段是对官方 gzip 流的**顺序字节切分**（第 i 段覆盖字节区间 [start, end]），顺序拼接即为完整官方文件；拼接流的整体 MD5 须等于官方 MD5（H1b 已验证通过）。

## 获取方式（两种，任选）

1. **直接下载官方文件**（推荐，最简单）：下载上述 URL，校验整体 MD5 = `86de3eaaba22288ed6b6712b1c3fcac3`。
2. **分段下载/续传**：按 `identity.json` 的 segment_bytes 以 HTTP Range 请求逐段获取，逐段校验分段 MD5，再校验拼接流整体 MD5。

## 流式读取方法（H1b 已验证的用法）

归档为 gzip 压缩 tar，成员为 `protein_faa_reps/{bacteria|archaea}/{RS_GCF|GB_GCA}_<accession>_protein.faa.gz`（每基因组一个再压缩的 FASTA；另有一个非蛋白成员 gtdb_release_tk.log）。H1b 的做法：

1. 用顺序拼接的段读取器（Python `io.RawIOBase` 实现，逐段校验 MD5）包装成分段流；
2. 外层 `gzip.GzipFile` 解压 → `tarfile.open(mode="r|")` 流式遍历成员；
3. 每个成员再经一层 `gzip.GzipFile` 解压得到该基因组的蛋白 FASTA（Prodigal 原始表头，首个 token 为 `fasta_primary_id`，形如 `NC_009515.1_1`）。
4. 全程流式，内存占用为常数级；完整遍历约 54 分钟（16 线程机器上 I/O  bound）。

参考实现（H1b 第三步使用的抽取器，含逐段 MD5 校验与提前停止逻辑）见本 bundle 同级目录 `../04_registry_updates/` 之外的 H1b 工作区脚本；核心模式即上述四步。全量内容校验值：基因组 199,923、蛋白 618,638,921、拼接 FASTA 277,524,408,309 字节、MD5 `55e225917ce3c4316612d4262e878156`。

## 注意

- 本目录**不含**归档字节本体（131.9 GB）与任何中间抽取文件；字节请按上述方式从官方来源获取。
- H1b 构建的 DIAMOND 库（262 GB）同样不在此发布；其构建参数与校验和见 `../01_database_build/database_build_record.json`，按该记录可在约 48 分钟内复建（16 线程）。
