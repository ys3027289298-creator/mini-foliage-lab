# mini-foliage-lab

植被与草地渲染基础模块，C 实现，每目录独立构建可自测（`make test`）；部分模块
附带 `tools/model.py` 做独立蒙特卡洛/闭式解交叉验证（`make crosscheck`）。

| 目录 | 内容 |
|---|---|
| `blade/` | 草叶弯曲、弯曲区域、相位错开 |
| `collision/` | 草叶绕开玩家的碰撞弯曲 |
| `color/` | 双面叶片着色，正面与背面差异 |
| `density/` | 叶片计数、屏幕空间密度、LOD 淡出 |
| `lod/` | 距离 LOD 过渡带宽、固定随机键渐进剔除（防闪烁/可复现）、空间分层采样与块方差估块数、不均匀度/代价排序选型、动态生成分层失效反例（`make test` 43 项自检，`make crosscheck` Python 交叉验证） |
| `scatter/` | Poisson-disk 式拒绝采样与采样试验数 |
| `shadow/` | 仅近处草叶投射阴影 |
| `sway/` | 风致草叶摆动，刚度限制叶尖偏移 |
| `wind/` | 阵风传播、传播时间、区域风方差 |
