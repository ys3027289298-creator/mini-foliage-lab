# daylight

草色随一天变化：由太阳光谱 × 叶片反射率积分得到，而不是两点颜色插值。

`make test` 跑自检。会打印：

- `green_peak_cct` / `green_share_peak`：太阳光谱在绿区（500–570 nm）相对强度最高的色温与峰值份额
- `offset_morning` / `offset_noon` / `offset_evening`：三段各自相对「早晚两点插值」的 OkLab 色相偏移（度）
- `seam1` / `seam2`：分段边界处的偏移跳变（度）
- `noon_loss_pct`：把偏移平滑成连续场之后，正午绿色偏移的损失百分比
