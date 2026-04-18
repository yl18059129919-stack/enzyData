# SABIO + SKiD 扩展报告 (2026-03-31)

## 1. 原始来源完整度统计

- SABIO 原始聚合行: 75543
- SABIO 完整 (substrate + enzyme + product): 75100
- SABIO 缺 product: 1
- SABIO 缺 substrate: 139
- SABIO 缺 enzyme: 299
- SKiD 原始行: 25456
- SKiD 完整 (substrate + enzyme + product): 0
- SKiD 缺 product: 25456
- SKiD 缺 substrate: 0
- SKiD 缺 enzyme: 0

## 2. 最终新增数据量

- 新增总量: 27
- 来自 SABIO: 0
- 来自 SKiD: 27
- 文献驱动补全数量: 27

## 3. 严格约束说明

- 最终 CSV 未新增任何 schema 字段，严格沿用 catalog 的 31 列顺序。
- `source_paper_url` 与 `enzyme_name` 因 catalog 无对应字段，保留在 JSON 报告和内存处理过程中，未强塞进最终 CSV。
- 对 catalog 的严格三元组去重只在 sequence-backed 子集上可精确执行；对无 sequence 的 catalog 主体额外做了 chemistry-level 保守去重。

## 4. 未补全数据示例

- [SABIO] 12617 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 12618 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 12619 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 12620 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 13013 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 12427 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 10757 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 10262 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 1083 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 10288 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 11311 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 11320 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 11326 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 11331 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 11335 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 12172 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 12180 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 12841 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 13167 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 12842 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 13168 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 12840 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 11313 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 11323 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.
- [SABIO] 11328 | deduped_against_catalog | Substrate-product chemistry already present in the catalog; conservatively excluded because the catalog lacks sequence coverage for most rows.