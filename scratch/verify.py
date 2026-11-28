import math

# ---- 代表性坡面：坡度 theta = 30 deg（rise/run = tan30）----
theta = math.radians(30.0)
s, c = math.sin(theta), math.cos(theta)

# 坡面法线（竖直 y 向上，x 水平）；切向（上坡）
nx, ny = -s, c          # 指向坡面外侧（上坡一侧法线 x 分量为负）
tx, ty = c, s           # 上坡切向
print("normal=(%+.4f,%+.4f) tangent=(%+.4f,%+.4f)" % (nx, ny, tx, ty))
print("normal . tangent (应为0) =", nx*tx + ny*ty)
print("normal 模长 =", math.hypot(nx, ny))

# 偏差1：根部 —— 竖直 up=(0,1) 与坡面法线夹角 = theta
up = (0.0, 1.0)
ang_up = math.degrees(math.acos(up[0]*nx + up[1]*ny))
print("偏差1 根部 up vs 法线 = %.2f deg" % ang_up)

# 偏差2：叶片 —— 水平弯曲方向下坡 h=(1,0)；与切平面夹角 + 侵入分量
h = (1.0, 0.0)
ang_bend = math.degrees(math.acos(max(-1, min(1, h[0]*tx + h[1]*ty))))
pen = h[0]*nx + h[1]*ny            # 沿法线分量；负=指向坡内
print("偏差2 弯曲方向 vs 切平面夹角 = %.2f deg, 侵入坡内的法线分量 = %.4f (= -sin theta)" % (ang_bend, pen))
# 水平方向绕竖直一周：法线分量 n·h 取正负各半 -> 一半指向坡内
print("       水平方向中指向坡内的比例 = 0.50, 侵入幅度 |sin theta| = %.4f" % s)

# 偏差3：光照 —— 竖直伪法线 vs 坡面法线，与偏差1同一夹角
print("偏差3 光照 伪法线(竖直) vs 坡面法线 = %.2f deg" % ang_up)

# ---- 平滑宽度：法线在 W 内从竖直(0) 过渡到坡面(theta)，相邻草(间距 L)倒向差 <= delta ----
L = 0.05                 # m，相邻草间距（400 株/m2 -> 1/sqrt(400)=0.05）
delta = math.radians(5)  # 可接受相邻倒向差 5 deg
W = theta * L / delta
print("平滑宽度 W = theta*L/delta = %.4f m (theta=30deg, L=0.05m, delta=5deg)" % W)
# 核验过渡带内每步倒向差
nstep = W / L
print("过渡带步数 = %.1f, 每步倒向差 = %.3f deg (<=5)" % (nstep, math.degrees(theta/nstep)))

# ---- 密度系数：实际面积/投影面积 = sec theta ----
k = 1.0 / c
print("密度系数 k = sec30 = %.4f" % k)
# 只修方向不补密度：撒点按投影面积，坡上实际密度 = rho/k
gap_flat = 1 - 1.0/k          # 相对平地少的比例
gap_target = 1 - (1.0/k)      # 相对修正后目标的缺口
print("只修方向: 坡上密度/平地 = %.4f, 比平地低 %.2f%%" % (1/k, 100*gap_flat))
print("相对修正目标缺口 = %.2f%% (=1-cos theta)" % (100*gap_target))
# 20% 容差区间
print("sec30 的 ±20%% 区间 = [%.3f, %.3f]" % (k*0.8, k*1.2))
