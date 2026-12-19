# 有界素数间隔的局部估计优化

Refinements of Local Estimates for Bounded Prime Gaps

## 项目简介

本项目基于 Jihao Liu 关于有界素数间隔的第六版预印本，探索两项分区求和及限制损失的局部优化。

## 实验结果

在沿用原稿其余估计和192个频率截断的条件下，末步正余量下界发生如下变化（单位为百万分之一）。

| 计算阶段 | 正余量下界 |
| --- | ---: |
| 原始估计 | 71.394337692673 |
| 分区估计优化 | 81.287393599436 |
| 限制损失优化 | 82.103991709436 |

素数间隔上界仍为156。

## 文件说明

- prime_gap_156.pdf：数学推导与实验报告
- verify_156.py：Python数值验证程序

## 研究声明

本项目由ChatGPT辅助完成，属于探索性数学实验。

相关推导尚待独立复核，未确认原创性，不构成新的素数间隔纪录或完整的独立证明。

欢迎提出问题与改进建议。

## Reference

Jihao Liu, Infinitely many prime pairs with gap no larger than 156, v6.

https://jihaoliu.org/abs/2612.0029v6/
