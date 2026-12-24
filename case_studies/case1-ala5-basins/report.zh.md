# Auto-MD 结果报告：ala5_rama_custom

写于 2026-12-24 04:55，电脑“lynn”，文件夹 /home/lynn/Desktop/MDAgent1/runs/ala5_rama_custom，Auto-MD 0.1.0b6。

## 问题

- 目标量：主链构象区（rama:A:2, rama:A:3, rama:A:4）：各构象区比例、构象区之间的转变统计（速率和停留时间）、自由能差和 φ/ψ 自由能面。
- 用户的原话：Build the peptide Ac-AAAAA-NH2 and give the Ramachandran basin populations of residues 2, 3 and 4 using the five specified custom regions.
- 要求的精度：每个比例的误差不超过 0.05，按 95% 置信序列（可以任意多次判断）。
- 转变速率：主要转变的相对误差不超过 0.25；自由能面：低自由能区域里每格误差不超过 0.5 kcal/mol。
- Ramachandran basin 的定义（φ 从,到,ψ 从,到，单位度）：alpha_R:-180,0,-120,50;ppII:-100,0,50,-120;beta:-180,-100,50,-120;alpha_L:0,180,-60,100;other:0,180,100,-60；核心区边缘留 10°。β-turn 用 I 型和 II 型两个中心。
- agent 可以自己做的事：stop_early, add_replicas。
- 目标：residues A:2-4

## 模拟了什么

- 输入 /home/lynn/Desktop/MDAgent1/structures/peptide_Ac-AAAAA-NH2_extended.pdb；力场 charmm36m；pH 7.0；0.15 M Na+Cl；水盒子 cube，边距 1.0 nm。配体被去掉了，模拟的是不含配体的蛋白。
- 温度 300 K；普通 MD 10 条重复，每条 169 ns。
- 力场：CHARMM36m。CHARMM36m（Huang 2017, doi:10.1038/nmeth.4067）和 ff19SB + OPC（Tian 2020, doi:10.1021/acs.jctc.9b00591）都是为柔性和无序的链设计的。肽的螺旋和折叠比例仍然强烈依赖力场。结果很重要时，请用另一个力场再跑一次并比较。
- 分辨率：全原子 + 显式水，因为φ/ψ 角需要骨架原子 N、CA、C，而粗粒化模型固定了骨架二面角。
- 计算量：生产 1691 ns（所有重复相加），加上 10 条重复的平衡 6 ns，合计 1697 ns，实际用了 35.9 小时。

## 结论

全部 3 个项目都达到了要求的精度。下面的比例可以作为这个力场和条件下的平衡比例，引用时请附上误差。

| 项目 | 比例 ± 标准误差 | 来自 | 达到要求 | 判断 |
|---|---|---|---|---|
| rama:A:3 | alpha_R 0.19 ± 0.02, ppII 0.59 ± 0.01, beta 0.17 ± 0.01, alpha_L 0.02 ± 0.01, other 0.02 ± 0.01 | 普通 MD | 是 | ok |
| rama:A:4 | alpha_R 0.21 ± 0.01, ppII 0.59 ± 0.01, beta 0.18 ± 0.00, alpha_L 0.02 ± 0.01, other 0.01 ± 0.00 | 普通 MD | 是 | ok |
| rama:A:2 | alpha_R 0.22 ± 0.02, ppII 0.58 ± 0.01, beta 0.17 ± 0.00, alpha_L 0.01 ± 0.00, other 0.01 ± 0.00 | 普通 MD | 是 | ok |

## 主链构象区：每个量单独判断

区间是 95% 置信区间的半宽（区间系数 3.66）。“已收敛”是 agent 只凭自己的轨迹作出的判断；一个量没收敛，就单独写明，不和其他量一起宣布收敛。

### rama:A:2（phi of residue 2，psi of residue 2）

| 量 | 结果 | 判断 |
|---|---|---|
| 各构象区比例 | alpha_R 0.224 ± 0.059, ppII 0.578 ± 0.048, beta 0.173 ± 0.015, alpha_L 0.015 ± 0.011, other 0.010 ± 0.011 | 未收敛 |
| 自由能差 G(ppII) − G(alpha_R) | -0.95 ± 0.35 kT | 已收敛 |
| 速率 alpha_R->ppII | 0.667 ± 0.153 /ns (观察到 253 次) | 未收敛 |
| 速率 ppII->alpha_R | 0.253 ± 0.0588 /ns (观察到 247 次) | 未收敛 |
| φ/ψ 自由能图 | ![rama:A:2](landscape_rama_A_2.svg) | 已收敛 (两半数据的 JS 散度 0.004 bit) |

每条重复的状态变化次数：[2880, 3114, 3341, 3215, 3025, 2985, 3196, 3394, 2954, 2892]。少于 4 次的重复不足以支撑比例的估计。

### rama:A:3（phi of residue 3，psi of residue 3）

| 量 | 结果 | 判断 |
|---|---|---|
| 各构象区比例 | alpha_R 0.190 ± 0.059, ppII 0.595 ± 0.055, beta 0.173 ± 0.018, alpha_L 0.023 ± 0.018, other 0.019 ± 0.018 | 未收敛 |
| 自由能差 G(ppII) − G(alpha_R) | -1.14 ± 0.40 kT | 已收敛 |
| 速率 alpha_R->ppII | 0.745 ± 0.176 /ns (观察到 240 次) | 未收敛 |
| 速率 ppII->alpha_R | 0.244 ± 0.0569 /ns (观察到 245 次) | 未收敛 |
| φ/ψ 自由能图 | ![rama:A:3](landscape_rama_A_3.svg) | 已收敛 (两半数据的 JS 散度 0.003 bit) |

每条重复的状态变化次数：[2887, 2925, 2565, 2877, 2770, 2576, 2895, 2605, 2640, 2778]。少于 4 次的重复不足以支撑比例的估计。

### rama:A:4（phi of residue 4，psi of residue 4）

| 量 | 结果 | 判断 |
|---|---|---|
| 各构象区比例 | alpha_R 0.207 ± 0.051, ppII 0.587 ± 0.044, beta 0.177 ± 0.015, alpha_L 0.017 ± 0.018, other 0.012 ± 0.011 | 未收敛 |
| 自由能差 G(ppII) − G(alpha_R) | -1.04 ± 0.32 kT | 已收敛 |
| 速率 alpha_R->ppII | 0.798 ± 0.174 /ns (观察到 280 次) | 未收敛 |
| 速率 ppII->alpha_R | 0.29 ± 0.0626 /ns (观察到 288 次) | 未收敛 |
| φ/ψ 自由能图 | ![rama:A:4](landscape_rama_A_4.svg) | 已收敛 (两半数据的 JS 散度 0.004 bit) |

每条重复的状态变化次数：[2756, 2723, 2969, 2904, 2849, 2701, 2911, 2974, 2793, 3278]。少于 4 次的重复不足以支撑比例的估计。

## agent 的决策

- **开始：** 5 条重复，每条 1 ns。这一次查看只用来规划，不允许停，所以不消耗显著性水平。之后每 5 ns 查看一次，次数不限；区间用置信序列，看多少次都成立。限制：总预算 10000 ns，每条最多 2000 ns，最多 10 条。
- **查看** (2026-12-22 17:03:49): Look 1 (planning only) at 5 × 1 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 6 ns and looking again. Next: 5 × 6 ns.
- **查看** (2026-12-22 17:29:45): Look 2 at 5 × 6 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 11 ns and looking again. Next: 5 × 11 ns.
- **查看** (2026-12-22 17:52:55): Look 3 at 5 × 11 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 16 ns and looking again. Next: 5 × 16 ns.
- **查看** (2026-12-22 18:29:46): Look 4 at 5 × 16 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 21 ns and looking again. Next: 5 × 21 ns.
- **查看** (2026-12-22 19:05:31): Look 5 at 5 × 21 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 26 ns and looking again. Next: 5 × 26 ns.
- **查看** (2026-12-22 19:30:17): Look 6 at 5 × 26 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 31 ns and looking again. Next: 5 × 31 ns.
- **查看** (2026-12-22 19:52:53): Look 7 at 5 × 31 ns: the spread between 5 replicas is too uncertain to project from; adding replicas to measure it (10 replicas of 34.1 ns). Next: 10 × 34.1 ns.
- **查看** (2026-12-22 22:43:58): Look 8 at 10 × 34.1 ns: projected: 10 replicas of 118 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 39.1 ns.
- **查看** (2026-12-22 23:30:12): Look 9 at 10 × 39.1 ns: projected: 10 replicas of 118 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 44.1 ns.
- **查看** (2026-12-23 00:28:37): Look 10 at 10 × 44.1 ns: projected: 10 replicas of 157 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 49.1 ns.
- **查看** (2026-12-23 02:09:42): Look 11 at 10 × 49.1 ns: projected: 10 replicas of 146 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 54.1 ns.
- **查看** (2026-12-23 04:02:53): Look 12 at 10 × 54.1 ns: projected: 10 replicas of 146 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 59.1 ns.
- **查看** (2026-12-23 05:42:32): Look 13 at 10 × 59.1 ns: projected: 10 replicas of 1.87e+03 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 64.1 ns.
- **查看** (2026-12-23 07:20:18): Look 14 at 10 × 64.1 ns: projected: 10 replicas of 149 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 69.1 ns.
- **查看** (2026-12-23 08:05:50): Look 15 at 10 × 69.1 ns: projected: 10 replicas of 157 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 74.1 ns.
- **查看** (2026-12-23 08:51:21): Look 16 at 10 × 74.1 ns: projected: 10 replicas of 161 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 79.1 ns.
- **查看** (2026-12-23 09:36:54): Look 17 at 10 × 79.1 ns: projected: 10 replicas of 165 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 84.1 ns.
- **查看** (2026-12-23 10:22:28): Look 18 at 10 × 84.1 ns: projected: 10 replicas of 214 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 89.1 ns.
- **查看** (2026-12-23 11:15:10): Look 19 at 10 × 89.1 ns: projected: 10 replicas of 223 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 94.1 ns.
- **查看** (2026-12-23 13:00:07): Look 20 at 10 × 94.1 ns: projected: 10 replicas of 201 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 99.1 ns.
- **查看** (2026-12-23 13:49:28): Look 21 at 10 × 99.1 ns: projected: 10 replicas of 214 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 104 ns.
- **查看** (2026-12-23 14:34:58): Look 22 at 10 × 104 ns: projected: 10 replicas of 196 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 109 ns.
- **查看** (2026-12-23 15:20:32): Look 23 at 10 × 109 ns: projected: 10 replicas of 205 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 114 ns.
- **查看** (2026-12-23 16:06:06): Look 24 at 10 × 114 ns: projected: 10 replicas of 207 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 119 ns.
- **查看** (2026-12-23 16:51:39): Look 25 at 10 × 119 ns: projected: 10 replicas of 214 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 124 ns.
- **查看** (2026-12-23 17:37:13): Look 26 at 10 × 124 ns: projected: 10 replicas of 200 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 129 ns.
- **查看** (2026-12-23 18:24:38): Look 27 at 10 × 129 ns: projected: 10 replicas of 207 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 134 ns.
- **查看** (2026-12-23 19:51:34): Look 28 at 10 × 134 ns: projected: 10 replicas of 206 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 139 ns.
- **查看** (2026-12-23 20:37:32): Look 29 at 10 × 139 ns: projected: 10 replicas of 211 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 144 ns.
- **查看** (2026-12-23 21:23:11): Look 30 at 10 × 144 ns: projected: 10 replicas of 215 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 149 ns.
- **查看** (2026-12-23 22:31:25): Look 31 at 10 × 149 ns: projected: 10 replicas of 220 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 154 ns.
- **查看** (2026-12-23 23:17:05): Look 32 at 10 × 154 ns: projected: 10 replicas of 205 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 159 ns.
- **查看** (2026-12-24 00:03:00): Look 33 at 10 × 159 ns: projected: 10 replicas of 209 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 164 ns.
- **查看** (2026-12-24 02:14:42): Look 34 at 10 × 164 ns: projected: 10 replicas of 238 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 169 ns.
- **查看** (2026-12-24 04:55:38): STOP at look 35 (10 × 169 ns): every item that plain MD can answer is precise enough and adequately sampled.
- **停止：** STOP。every item that plain MD can answer is precise enough and adequately sampled。

**成本：** 生产 1691 ns（所有重复相加），加上平衡共 1697 ns，实际用了 35.9 小时。用了预算的 17%，比把预算跑满省了 83%。这个节省是相对预算的，不是相对“达到同样准确度的固定方案”；后者要用实验 A 那样的基准测试才量得出。

## basin 之间的转变和自由能面

速率的误差按转变次数的泊松误差算（假设在 basin 核心之间的跳跃是马尔可夫的；有相关时会偏小）。平均停留时间 = 在这个 basin 的总时间 / 离开它的次数。没见过的转变，速率记为 0，误差约为一次事件。

**rama:A:2**
- alpha_R→ppII 0.667 ± 0.042 /ns; alpha_R→beta 1.06 ± 0.053 /ns; alpha_R→alpha_L 0.0422 ± 0.011 /ns; alpha_R→other 0.0158 ± 0.0065 /ns
- ppII→alpha_R 0.253 ± 0.016 /ns; ppII→beta 14.8 ± 0.12 /ns; ppII→alpha_L 0.0737 ± 0.0087 /ns; ppII→other 0.0276 ± 0.0053 /ns
- beta→alpha_R 1.42 ± 0.07 /ns; beta→ppII 49.6 ± 0.41 /ns; beta→alpha_L 0.0376 ± 0.011 /ns; beta→other 0.451 ± 0.039 /ns
- alpha_L→alpha_R 0.508 ± 0.14 /ns; alpha_L→ppII 2.81 ± 0.33 /ns; alpha_L→beta 0.508 ± 0.14 /ns; alpha_L→other 3.4 ± 0.36 /ns
- other→alpha_R 0.242 ± 0.12 /ns; other→ppII 0.846 ± 0.23 /ns; other→beta 9.01 ± 0.74 /ns; other→alpha_L 5.14 ± 0.56 /ns
- 平均停留时间（离开次数）：alpha_R 0.559 ± 0.021 ns (678); ppII 0.0659 ± 0.00054 ns (14831); beta 0.0194 ± 0.00016 ns (15050); alpha_L 0.138 ± 0.01 ns (185); other 0.0656 ± 0.0041 ns (252)
- 各 basin 里自由能最低处（φ, ψ）：alpha_R 0.73 ± 0.04 kcal/mol (-67.5°, -37.5°); ppII 0 ± 0.01 kcal/mol (-67.5°, 142.5°); beta 1.08 ± 0.02 kcal/mol (-142.5°, 157.5°); alpha_L 2.38 ± 0.08 kcal/mol (67.5°, 22.5°); other 2.69 ± 0.14 kcal/mol (52.5°, -157.5°)
- 自由能面（普通 MD）：/home/lynn/Desktop/MDAgent1/runs/ala5_rama_custom/backbone/rama_A_2_fes.csv（也有 .npz）

**rama:A:3**
- alpha_R→ppII 0.745 ± 0.048 /ns; alpha_R→beta 1.2 ± 0.061 /ns; alpha_R→alpha_L 0.0435 ± 0.012 /ns; alpha_R→other 0.0217 ± 0.0082 /ns
- ppII→alpha_R 0.244 ± 0.016 /ns; ppII→beta 12.7 ± 0.11 /ns; ppII→alpha_L 0.0666 ± 0.0081 /ns; ppII→other 0.0189 ± 0.0043 /ns
- beta→alpha_R 1.32 ± 0.067 /ns; beta→ppII 43.8 ± 0.39 /ns; beta→alpha_L 0.00685 ± 0.0048 /ns; beta→other 0.404 ± 0.037 /ns
- alpha_L→alpha_R 0.287 ± 0.087 /ns; alpha_L→ppII 1.75 ± 0.21 /ns; alpha_L→beta 0.0783 ± 0.045 /ns; alpha_L→other 2.95 ± 0.28 /ns
- other→alpha_R 0.154 ± 0.069 /ns; other→ppII 0.553 ± 0.13 /ns; other→beta 3.78 ± 0.34 /ns; other→alpha_L 3.41 ± 0.32 /ns
- 平均停留时间（离开次数）：alpha_R 0.498 ± 0.02 ns (646); ppII 0.0767 ± 0.00067 ns (13120); beta 0.022 ± 0.00019 ns (13301); alpha_L 0.198 ± 0.014 ns (194); other 0.127 ± 0.0079 ns (257)
- 各 basin 里自由能最低处（φ, ψ）：alpha_R 0.84 ± 0.06 kcal/mol (-67.5°, -37.5°); ppII 0 ± 0.01 kcal/mol (-67.5°, 142.5°); beta 1.1 ± 0.03 kcal/mol (-142.5°, 157.5°); alpha_L 2.15 ± 0.11 kcal/mol (67.5°, 22.5°); other 2.35 ± 0.13 kcal/mol (52.5°, -157.5°)
- 自由能面（普通 MD）：/home/lynn/Desktop/MDAgent1/runs/ala5_rama_custom/backbone/rama_A_3_fes.csv（也有 .npz）

**rama:A:4**
- alpha_R→ppII 0.798 ± 0.048 /ns; alpha_R→beta 1.37 ± 0.062 /ns; alpha_R→alpha_L 0.0399 ± 0.011 /ns; alpha_R→other 0.0143 ± 0.0064 /ns
- ppII→alpha_R 0.29 ± 0.017 /ns; ppII→beta 13.5 ± 0.12 /ns; ppII→alpha_L 0.0544 ± 0.0074 /ns; ppII→other 0.00907 ± 0.003 /ns
- beta→alpha_R 1.59 ± 0.073 /ns; beta→ppII 44.5 ± 0.39 /ns; beta→alpha_L 0.02 ± 0.0082 /ns; beta→other 0.427 ± 0.038 /ns
- alpha_L→alpha_R 0.415 ± 0.12 /ns; alpha_L→ppII 1.93 ± 0.26 /ns; alpha_L→beta 0.242 ± 0.091 /ns; alpha_L→other 3.56 ± 0.35 /ns
- other→alpha_R 0.306 ± 0.12 /ns; other→ppII 0.56 ± 0.17 /ns; other→beta 6.26 ± 0.56 /ns; other→alpha_L 5.3 ± 0.52 /ns
- 平均停留时间（离开次数）：alpha_R 0.45 ± 0.016 ns (779); ppII 0.0724 ± 0.00062 ns (13699); beta 0.0215 ± 0.00018 ns (13958); alpha_L 0.163 ± 0.012 ns (178); other 0.0805 ± 0.0052 ns (244)
- 各 basin 里自由能最低处（φ, ψ）：alpha_R 0.8 ± 0.05 kcal/mol (-67.5°, -37.5°); ppII 0 ± 0.01 kcal/mol (-67.5°, 142.5°); beta 1.09 ± 0.02 kcal/mol (-142.5°, 157.5°); alpha_L 2.32 ± 0.19 kcal/mol (67.5°, 22.5°); other 2.58 ± 0.13 kcal/mol (52.5°, -157.5°)
- 自由能面（普通 MD）：/home/lynn/Desktop/MDAgent1/runs/ala5_rama_custom/backbone/rama_A_4_fes.csv（也有 .npz）

## 为什么停下

- 普通 MD：达到目标，每条 169 ns（预算 2000 ns）

agent 采取或建议过的动作：

- 2026-12-22 17:03:49 plain_md extend (已执行): Look 1 (planning only) at 5 × 1 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 6 ns and looking again. Next: 5 × 6 ns.
- 2026-12-22 17:29:45 plain_md extend (已执行): Look 2 at 5 × 6 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 11 ns and looking again. Next: 5 × 11 ns.
- 2026-12-22 17:52:55 plain_md extend (已执行): Look 3 at 5 × 11 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 16 ns and looking again. Next: 5 × 16 ns.
- 2026-12-22 18:29:46 plain_md extend (已执行): Look 4 at 5 × 16 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 21 ns and looking again. Next: 5 × 21 ns.
- 2026-12-22 19:05:31 plain_md extend (已执行): Look 5 at 5 × 21 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 26 ns and looking again. Next: 5 × 26 ns.
- 2026-12-22 19:30:17 plain_md extend (已执行): Look 6 at 5 × 26 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 31 ns and looking again. Next: 5 × 31 ns.
- 2026-12-22 19:52:53 plain_md add_replicas (已执行): Look 7 at 5 × 31 ns: the spread between 5 replicas is too uncertain to project from; adding replicas to measure it (10 replicas of 34.1 ns). Next: 10 × 34.1 ns.
- 2026-12-22 22:43:58 plain_md extend (已执行): Look 8 at 10 × 34.1 ns: projected: 10 replicas of 118 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 39.1 ns.
- 2026-12-22 23:30:12 plain_md extend (已执行): Look 9 at 10 × 39.1 ns: projected: 10 replicas of 118 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 44.1 ns.
- 2026-12-23 00:28:37 plain_md extend (已执行): Look 10 at 10 × 44.1 ns: projected: 10 replicas of 157 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 49.1 ns.
- 2026-12-23 02:09:42 plain_md extend (已执行): Look 11 at 10 × 49.1 ns: projected: 10 replicas of 146 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 54.1 ns.
- 2026-12-23 04:02:53 plain_md extend (已执行): Look 12 at 10 × 54.1 ns: projected: 10 replicas of 146 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 59.1 ns.
- 2026-12-23 05:42:32 plain_md extend (已执行): Look 13 at 10 × 59.1 ns: projected: 10 replicas of 1.87e+03 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 64.1 ns.
- 2026-12-23 07:20:18 plain_md extend (已执行): Look 14 at 10 × 64.1 ns: projected: 10 replicas of 149 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 69.1 ns.
- 2026-12-23 08:05:50 plain_md extend (已执行): Look 15 at 10 × 69.1 ns: projected: 10 replicas of 157 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 74.1 ns.
- 2026-12-23 08:51:21 plain_md extend (已执行): Look 16 at 10 × 74.1 ns: projected: 10 replicas of 161 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 79.1 ns.
- 2026-12-23 09:36:54 plain_md extend (已执行): Look 17 at 10 × 79.1 ns: projected: 10 replicas of 165 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 84.1 ns.
- 2026-12-23 10:22:28 plain_md extend (已执行): Look 18 at 10 × 84.1 ns: projected: 10 replicas of 214 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 89.1 ns.
- 2026-12-23 11:15:10 plain_md extend (已执行): Look 19 at 10 × 89.1 ns: projected: 10 replicas of 223 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 94.1 ns.
- 2026-12-23 13:00:07 plain_md extend (已执行): Look 20 at 10 × 94.1 ns: projected: 10 replicas of 201 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 99.1 ns.
- 2026-12-23 13:49:28 plain_md extend (已执行): Look 21 at 10 × 99.1 ns: projected: 10 replicas of 214 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 104 ns.
- 2026-12-23 14:34:58 plain_md extend (已执行): Look 22 at 10 × 104 ns: projected: 10 replicas of 196 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 109 ns.
- 2026-12-23 15:20:32 plain_md extend (已执行): Look 23 at 10 × 109 ns: projected: 10 replicas of 205 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 114 ns.
- 2026-12-23 16:06:06 plain_md extend (已执行): Look 24 at 10 × 114 ns: projected: 10 replicas of 207 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 119 ns.
- 2026-12-23 16:51:39 plain_md extend (已执行): Look 25 at 10 × 119 ns: projected: 10 replicas of 214 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 124 ns.
- 2026-12-23 17:37:13 plain_md extend (已执行): Look 26 at 10 × 124 ns: projected: 10 replicas of 200 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 129 ns.
- 2026-12-23 18:24:38 plain_md extend (已执行): Look 27 at 10 × 129 ns: projected: 10 replicas of 207 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 134 ns.
- 2026-12-23 19:51:34 plain_md extend (已执行): Look 28 at 10 × 134 ns: projected: 10 replicas of 206 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 139 ns.
- 2026-12-23 20:37:32 plain_md extend (已执行): Look 29 at 10 × 139 ns: projected: 10 replicas of 211 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 144 ns.
- 2026-12-23 21:23:11 plain_md extend (已执行): Look 30 at 10 × 144 ns: projected: 10 replicas of 215 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 149 ns.
- 2026-12-23 22:31:25 plain_md extend (已执行): Look 31 at 10 × 149 ns: projected: 10 replicas of 220 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 154 ns.
- 2026-12-23 23:17:05 plain_md extend (已执行): Look 32 at 10 × 154 ns: projected: 10 replicas of 205 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 159 ns.
- 2026-12-24 00:03:00 plain_md extend (已执行): Look 33 at 10 × 159 ns: projected: 10 replicas of 209 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 164 ns.
- 2026-12-24 02:14:42 plain_md extend (已执行): Look 34 at 10 × 164 ns: projected: 10 replicas of 238 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 169 ns.
- 2026-12-24 04:55:38 plain_md stop (已执行): STOP at look 35 (10 × 169 ns): every item that plain MD can answer is precise enough and adequately sampled.

## 可信度和限制

- 误差考虑了时间相关（分块平均）和重复之间的差别。这些检查能发现采样不足，但不能证明采样充分。
- 结果只对所用的力场、温度和体系成立。

## 文件

```
Output files are on computer 'lynn', in folder /home/lynn/Desktop/MDAgent1/runs/ala5_rama_custom
  status.json                          latest plain MD diagnosis: populations, errors and verdict of every item (1 file)
  landscape_*.svg                      phi/psi free-energy landscape of a backbone observable (figure) (3 files)
  landscape_*.csv                      phi/psi free-energy landscape of a backbone observable (every 10 degree bin) (3 files)
  protein.pdb                          topology for all .dcd files (protein atoms only) (1 file)
  replica_<i>_part<k>.dcd              plain MD trajectory of replica i, round k (350 files)
  backbone/*_fes.csv                   phi/psi free-energy landscape of a residue: F and its error per bin (kcal/mol) (3 files)
  backbone/*_fes.npz                   the same landscape as numpy arrays (edges_deg, free_energy_kcal, error_kcal, probability) (3 files)
  backbone/*_fes.png                   a picture of the landscape (only if matplotlib is installed) (3 files)
  backbone/*.json                      transition counts, rates and dwell times between basins, and the lowest F in each basin (3 files)
  report.zh.md, report.en.md           这份报告
```

## 还剩的问题

没有。
