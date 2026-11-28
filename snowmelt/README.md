# snowmelt

`make test` 跑自检。

雪融不按颜色插值，而按积雪覆盖率的空间分布绘制：

- `snow_cover(depth, aspect, melt)`：厚雪融得慢、朝南坡融得快，二者相减得到覆盖率。
- `melt_map_build`：逐点算覆盖率；`classify_cover` / `melt_map_render` 每点只取雪或枯草两色，交界就是覆盖率阈值的等值线，不会混出灰绿。
- `edge_width(slope)`：融化边缘的水平宽度 = `COVER_BAND / tan(坡度)`。
- `melt_map_cell_size(slope, error)`：网格步长取 `error × 边缘宽度`，默认 `error = 0.2`，即分辨率的边界定位误差不超过边缘宽度的两成。
