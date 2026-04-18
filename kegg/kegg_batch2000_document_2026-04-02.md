# KEGG 严格扩展 2000 档文档

## 1. 执行范围
- 批次规模: 2000 reactions
- 统计来源: 最新落盘输出文件
- 目标: 在严格约束下构建 triplets、missing-product pairs，并生成 catalog 扩展结果

## 2. 结果总览
- total_reactions: 2000
- valid_triplets: 326
- missing_product_pairs: 241
- merged_rows: 10170

## 3. 输出文件
- Triplets: [kegg_triplets_2026-04-01.csv](kegg_triplets_2026-04-01.csv)
- Missing-product pairs: [kegg_pairs_missing_product_2026-04-01.csv](kegg_pairs_missing_product_2026-04-01.csv)
- Expanded catalog: [selectivity_moe_trainable_catalog_expanded_kegg_2026-04-01.csv](selectivity_moe_trainable_catalog_expanded_kegg_2026-04-01.csv)
- JSON report: [kegg_expansion_report_2026-04-01.json](kegg_expansion_report_2026-04-01.json)

## 4. Schema 对齐校验
- triplets schema == catalog schema: True
- pairs schema == catalog schema: True
- merged schema == catalog schema: True

## 5. Source 使用统计
- sequence:
  - kegg_rest_api: 0
  - gene_cache: 969
  - genome_rest_api: 663
- smiles:
  - pubchem_cache: 0
  - pubchem_api: 0
  - local_name_map: 1260

## 6. 过滤统计
- missing_smiles: 3403
- missing_sequence: 207
- cofactor_removed: 2423
- ambiguous: 1075
- deduplicated: 17

## 7. 约束符合性说明
- 仅在同一 reaction 与同一 enzyme 记录内构建样本
- sequence 缺失样本已过滤，不进入输出
- product 缺失时仅进入 pairs 表，不做跨反应推断
- 三张输出表列顺序与 catalog 保持一致

## 8. 当前结论
2000 档已经产生可用增量数据，且通过 schema 一致性检查，可用于后续训练集拼接与人工复核。
