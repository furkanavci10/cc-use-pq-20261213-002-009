# SwellBench 波浪能缩比试验台

用一张试验单复算封闭矩形水槽的自由振荡、浮体取能与测站偏差。采用面密度为 1 kg/m² 的线性等效波动模型，所有样例为合成数据。结果供台架方案对照，不能直接折算实海况产量。

## 离线运行

Linux，Clang 14、CMake 3.25、C++17 标准库。仓库根目录执行以下命令。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
ctest --test-dir build --output-on-failure
./build/swell reference
./build/swell trace sheets/buoys.tank
./build/swell run sheets/recheck.tank
./build/swell memory sheets/corner.tank
cmake -S . -B safe -DSWELL_ASAN=ON -DCMAKE_BUILD_TYPE=Debug
cmake --build safe -j4
ctest --test-dir safe --output-on-failure
./safe/swell run sheets/corner.tank
```

普通构建的 memory 读取 Linux 进程 VmHWM，以 KiB 计。128×96 分格、500 步墙角机组工况上限 64 MiB。地址检查单独跑相同边界工况。三个例子分别会得到 QUALIFIED、REMEASURE、DERATE。业务未放行仍有完整报告，退出 0。输入错误退出 2，数值失衡或输出故障退出 3。修订整单后重新运行，无跨次状态。

## 试验单

空白分隔，井号后忽略。除观测修订外，每条记录实体只声明一次，窗口、机组、站名全局唯一（1 至 32 位 ASCII 字母、数字、下划线或连字符）。单位采用米、秒、千克。时刻用整数步号，零为初始。顺序自由。

```text
pool nx ny L W c
clock dt steps stride tolerance
wave mx my height rate
float id x y mass spring drag pto stroke grace watts z0 v0
window id first last
gauge id x y minimum rms peak
read id tick revision height
drop id tick revision
```

* 必填 pool 及 clock。每轴 8 至 512 格，长度、宽度及波速各在 0.01 至 10000。时间步至少 1e-10，步数 1 至 200000，正整数输出间隔，容差 1e-14 至 0.1。浮点输入有限且绝对值不超过 1e8。空间坐标含墙。运算预算按步数乘节点数不超过 1.5 亿、步数乘机数不超过 40 万、输出帧数乘节点数乘模态数不超过 1.6 亿、帧数乘（1 加机数、站数及模态数之和）不超过 20 万。每单 60000 行内，每行至多 1024 字节。
* wave 最多 24 个不同阶数组合，各轴阶数从零到该轴分格数。波高和波速初值分别叠加所给幅度乘 cos(mx π x/L) cos(my π y/W)。两者均为零也可用来追踪该模态。无 wave 为静水。
* 至多 64 台单自由度浮体，质量至少 1e-8，回复刚度、相对速度阻力、发电阻尼、越程容许秒数、最低平均瓦数非负，行程限值为正，最后两列为初位移与初速。配置浮体时需给 1 至 128 个非空时间窗，不能重叠，可相接或留空档。无浮体时不设窗口。
* 至多 128 站、50000 条观测操作。同站同拍取最高正整数版本。相同旧版本也必须内容一致。drop 撤销该拍，高版本 read 可恢复。全时段逐拍取模型值减观测值，按站累积偏差均值、均方根和最大绝对值（同峰取最早）。minimum 为所需有效拍数，1 至 steps+1，两个误差上限非负且允许相等。比测独立于输出频率。

## 模型和判读

水面 h 满足 h_tt = c² Δh 加浮体反力密度，四墙零法向导数，偶延拓四阶中心差分，边节点半权，角点四分之一权。机组读取双线性加权的水面速度 u，受力 F = drag (u−v)，质量乘加速度等于 F−spring z−pto v。反向按同一权重分配到水面再除节点质量。经典四阶 Runge–Kutta 同步推进状态和功。保守步长界为 0.8 除以最高无阻尼角频率上界与阻尼绝对行和界之和，叠放浮体共享水面节点，超界拒绝。

每拍核对水面动能、离散势能 −c²〈h,Δh〉/2、振子储能、累计电功 ∫pto v²dt 和相对滑移损失之和。相对初始值的误差以 max(初始能量,1e-12) 为分母。flow 按单步净机械功 ∫Fv dt 正负分开累计，零功忽略换向，residual 为净输入减电功和机内储能增量。trace 从零按 stride 及末拍输出水面模态投影、未追踪水能、浮体、站值，还列出所有有效观测配对和越程段。run 仅给首末能量及汇总。reference 用连续方程余弦解析解在同一物理时刻比较全域均方根、最大速度误差、墙和角点最大波高误差。四阶结论适用于光滑自由波，点力和双线性离格测量不作同阶承诺。

窗口按时间排序，电量取端点差，平均功率按整窗长度计算。逐步线性插值找 |z| 严格超过 stroke 的连续片段，到限即断，换窗重新计时，单段超出 grace 多于 1e-12 秒判 unsafe。越程仅作资格判别。低功率和越程独立计数。测站缺样优先 INCOMPLETE，超差 REMEASURE，均冻结全部认可电量。其余情况有任一机窗不合格为 DERATE，保留合格机窗电量；无机组 REFERENCE，无站 SIMULATION，有站且全合格 QUALIFIED。无测站时永不认可电量。gross 总是保留窗口原始发电量。
