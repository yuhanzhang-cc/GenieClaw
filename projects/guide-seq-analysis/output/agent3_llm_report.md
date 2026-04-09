# GUIDE-seq 脱靶分析报告

## 数据概览

| 指标 | 数值 |
|------|------|
| 总脱靶位点数 | 443 |
| 关键风险 (CRITICAL) | 2 |
| 高风险 (HIGH) | 15 |
| 中等风险 (MEDIUM) | 131 |
| 低风险 (LOW) | 210 |
| 可忽略 (MINIMAL) | 85 |

## 区域分布

| 区域类型 | 数量 |
|----------|------|
| intergenic | 158 |
| intron | 143 |
| exon | 93 |
| promoter | 49 |

## TOP 10 高风险位点

| 排名 | 位点名称 | 染色体 | 风险评分 | 风险等级 | 实验活性 |
|------|----------|--------|----------|----------|----------|
| 1 | tru_EMX1_chr2_73160998_7539 | chr2 | 90.0 | CRITICAL | 7539 |
| 2 | RNF2_chr1_185056773_6643 | chr1 | 86.4 | CRITICAL | 6643 |
| 3 | tru_VEGFA_site1_chr6_43737297_3729 | chr6 | 74.8 | HIGH | 3729 |
| 4 | EMX1_chr2_73160998_4521 | chr2 | 73.5 | HIGH | 4521 |
| 5 | VEGFA_site1_chr6_43737297_2685 | chr6 | 70.7 | HIGH | 2685 |
| 6 | VEGFA_site3_chr6_43737470_2440 | chr6 | 69.7 | HIGH | 2440 |
| 7 | HEK293_sgRNA1_chr9_110103704_1975 | chr9 | 67.9 | HIGH | 1975 |
| 8 | tru_VEGFA_site3_chr14_65569159_2698 | chr14 | 67.4 | HIGH | 2698 |
| 9 | EMX1_chr5_45359067_3123 | chr5 | 65.8 | HIGH | 3123 |
| 10 | HEK293_sgRNA4_chr20_31349772_1054 | chr20 | 64.2 | HIGH | 1054 |

## 详细风险位点信息

### tru_EMX1_chr2_73160998_7539
- **位置**: chr2:73160982-73161004 (+)
- **实验活性**: 7539 reads
- **错配数**: 0
- **区域类型**: exon
- **风险评分**: 90.0/100
- **风险等级**: CRITICAL
- **风险解释**: 高实验活性 + 关键基因组区域，极可能造成功能性损伤
- **细胞系**: U2OS
- **sgRNA**: GTCCGAGCAGAAGAAGAANGG
- **脱靶序列**: GTCCGAGCAGAAGAAGAAGGG

### RNF2_chr1_185056773_6643
- **位置**: chr1:185056765-185056789 (-)
- **实验活性**: 6643 reads
- **错配数**: 0
- **区域类型**: exon
- **风险评分**: 86.4/100
- **风险等级**: CRITICAL
- **风险解释**: 高实验活性 + 关键基因组区域，极可能造成功能性损伤
- **细胞系**: U2OS
- **sgRNA**: GTCATCTTAGTCATTACCTGNGG
- **脱靶序列**: GTCATCTTAGTCATTACCTGAGG

### tru_VEGFA_site1_chr6_43737297_3729
- **位置**: chr6:43737289-43737311 (-)
- **实验活性**: 3729 reads
- **错配数**: 0
- **区域类型**: exon
- **风险评分**: 74.8/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: U2OS
- **sgRNA**: GTGGGGGGAGTTTGCTCCNGG
- **脱靶序列**: GTGGGGGGAGTTTGCTCCTGG

### EMX1_chr2_73160998_4521
- **位置**: chr2:73160980-73161004 (+)
- **实验活性**: 4521 reads
- **错配数**: 0
- **区域类型**: promoter
- **风险评分**: 73.5/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: U2OS
- **sgRNA**: GAGTCCGAGCAGAAGAAGAANGG
- **脱靶序列**: GAGTCCGAGCAGAAGAAGAAGGG

### VEGFA_site1_chr6_43737297_2685
- **位置**: chr6:43737289-43737313 (-)
- **实验活性**: 2685 reads
- **错配数**: 0
- **区域类型**: exon
- **风险评分**: 70.7/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: U2OS
- **sgRNA**: GGGTGGGGGGAGTTTGCTCCNGG
- **脱靶序列**: GGGTGGGGGGAGTTTGCTCCTGG

### VEGFA_site3_chr6_43737470_2440
- **位置**: chr6:43737452-43737476 (+)
- **实验活性**: 2440 reads
- **错配数**: 0
- **区域类型**: exon
- **风险评分**: 69.7/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: U2OS
- **sgRNA**: GGTGAGTGAGTGTGTGCGTGNGG
- **脱靶序列**: GGTGAGTGAGTGTGTGCGTGTGG

### HEK293_sgRNA1_chr9_110103704_1975
- **位置**: chr9:110103686-110103710 (+)
- **实验活性**: 1975 reads
- **错配数**: 0
- **区域类型**: exon
- **风险评分**: 67.9/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: 293
- **sgRNA**: GGGAAAGACCCAGCATCCGTNGG
- **脱靶序列**: GGGAAAGACCCAGCATCCGTGGG

### tru_VEGFA_site3_chr14_65569159_2698
- **位置**: chr14:65569151-65569172 (-)
- **实验活性**: 2698 reads
- **错配数**: 1
- **区域类型**: exon
- **风险评分**: 67.4/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: U2OS
- **sgRNA**: GAGTGAGTGTGTGCGTGNGG
- **脱靶序列**: GAGTGAGTGTGTGTGTGGGG

### EMX1_chr5_45359067_3123
- **位置**: chr5:45359059-45359083 (-)
- **实验活性**: 3123 reads
- **错配数**: 2
- **区域类型**: exon
- **风险评分**: 65.8/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: U2OS
- **sgRNA**: GAGTCCGAGCAGAAGAAGAANGG
- **脱靶序列**: GAGTTAGAGCAGAAGAAGAAAGG

### HEK293_sgRNA4_chr20_31349772_1054
- **位置**: chr20:31349754-31349778 (+)
- **实验活性**: 1054 reads
- **错配数**: 0
- **区域类型**: exon
- **风险评分**: 64.2/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: 293
- **sgRNA**: GGCACTGCGGCTGGAGGTGGNGG
- **脱靶序列**: GGCACTGCGGCTGGAGGTGGGGG

### HEK293_sgRNA3_chr9_110184636_2074
- **位置**: chr9:110184618-110184642 (+)
- **实验活性**: 2074 reads
- **错配数**: 0
- **区域类型**: promoter
- **风险评分**: 63.8/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: 293
- **sgRNA**: GGCCCAGACTGAGCACGTGANGG
- **脱靶序列**: GGCCCAGACTGAGCACGTGATGG

### VEGFA_site3_chr11_68851138_1535
- **位置**: chr11:68851124-68851148 (+)
- **实验活性**: 1535 reads
- **错配数**: 1
- **区域类型**: exon
- **风险评分**: 62.8/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: U2OS
- **sgRNA**: GGTGAGTGAGTGTGTGCGTGNGG
- **脱靶序列**: GGTGAGTGAGTGTGTGCGGGTGG

### VEGFA_site2_chr6_43738562_540
- **位置**: chr6:43738554-43738578 (-)
- **实验活性**: 540 reads
- **错配数**: 0
- **区域类型**: exon
- **风险评分**: 62.1/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: U2OS
- **sgRNA**: GACCCCCTCCACCCCGCCTCNGG
- **脱靶序列**: GACCCCCTCCACCCCGCCTCCGG

### HEK293_sgRNA2_chr5_87240613_1670
- **位置**: chr5:87240595-87240619 (+)
- **实验活性**: 1670 reads
- **错配数**: 0
- **区域类型**: promoter
- **风险评分**: 62.1/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: 293
- **sgRNA**: GAACACAAAGCATAGACTGCNGG
- **脱靶序列**: GAACACAAAGCATAGACTGCGGG

### VEGFA_site3_chr22_37662824_1997
- **位置**: chr22:37662816-37662840 (-)
- **实验活性**: 1997 reads
- **错配数**: 2
- **区域类型**: exon
- **风险评分**: 61.3/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: U2OS
- **sgRNA**: GGTGAGTGAGTGTGTGCGTGNGG
- **脱靶序列**: GCTGAGTGAGTGTATGCGTGTGG

### VEGFA_site3_chr14_65569159_3125
- **位置**: chr14:65569151-65569175 (-)
- **实验活性**: 3125 reads
- **错配数**: 2
- **区域类型**: promoter
- **风险评分**: 61.3/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: U2OS
- **sgRNA**: GGTGAGTGAGTGTGTGCGTGNGG
- **脱靶序列**: AGTGAGTGAGTGTGTGTGTGGGG

### FANCF_chr11_22647338_4816
- **位置**: chr11:22647330-22647354 (-)
- **实验活性**: 4816 reads
- **错配数**: 0
- **区域类型**: intron
- **风险评分**: 61.2/100
- **风险等级**: HIGH
- **风险解释**: 高实验活性或位于重要区域，需要关注
- **细胞系**: U2OS
- **sgRNA**: GGAATCCCTTCTGCAGCACCNGG
- **脱靶序列**: GGAATCCCTTCTGCAGCACCTGG

### HEK293_sgRNA4_chr20_60010563_2475
- **位置**: chr20:60010544-60010568 (+)
- **实验活性**: 2475 reads
- **错配数**: 3
- **区域类型**: exon
- **风险评分**: 59.8/100
- **风险等级**: MEDIUM
- **风险解释**: 中等风险，建议验证
- **细胞系**: 293
- **sgRNA**: GGCACTGCGGCTGGAGGTGGNGG
- **脱靶序列**: TGCACTGCGGCCGGAGGAGGTGG

### tru_VEGFA_site3_chr10_98760588_319
- **位置**: chr10:98760580-98760601 (-)
- **实验活性**: 319 reads
- **错配数**: 1
- **区域类型**: exon
- **风险评分**: 57.9/100
- **风险等级**: MEDIUM
- **风险解释**: 中等风险，建议验证
- **细胞系**: U2OS
- **sgRNA**: GAGTGAGTGTGTGCGTGNGG
- **脱靶序列**: GAGTGAATGTGTGCGTGAGG

### tru_VEGFA_site3_chr5_115434677_215
- **位置**: chr5:115434660-115434681 (+)
- **实验活性**: 215 reads
- **错配数**: 1
- **区域类型**: exon
- **风险评分**: 57.5/100
- **风险等级**: MEDIUM
- **风险解释**: 中等风险，建议验证
- **细胞系**: U2OS
- **sgRNA**: GAGTGAGTGTGTGCGTGNGG
- **脱靶序列**: GGGTGAGTGTGTGCGTGAGG


---
*报告生成时间: 2026-04-08 20:29:15*
