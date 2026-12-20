---
title: yukicoder No.3888 Watch SASUKE! (NoviSteps 6Q)
documentation_of: ./yukicoder_3888_YesNo.test.cpp
description: 
index: 
---

## 問題概要
SASUKE2026 は、$12$ 月 $23$ 日と $24$ 日の両立、$18$ 時 $00$ 分 $00$ 秒から $22$ 時 $00$ 分 $00$ 秒まで放送される。

$M$ 月 $D$ 日 $h$ 時 $m$ 分 $30$ 秒が SASUKE 放送中であるかどうかを判定せよ。


## 解法メモ
$m$ の値は関係ない。以下の条件をすべて満たすかどうかを判定すればよい。

- $M = 12$
- $D  = 23$ or $D = 24$
- $18 \le h < 22$
