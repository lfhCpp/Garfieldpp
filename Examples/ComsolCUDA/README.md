# COMSOL 周期单元中的空间电荷与 CUDA 电子漂移

从 [drift.cu](drift.cu) 开始。示例包含手工生成的 COMSOL 格式数据，无需安装 COMSOL。需要启用 CUDA 的 Garfield++、ROOT、CMake 和 nvcc。

## 运行

在此目录运行，先将 `GARFIELD_INSTALL` 指向已安装的 Garfield++，并加载 ROOT 环境。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="$GARFIELD_INSTALL;$(root-config --prefix)"
cmake --build build -j 2
cd build
./comsol_cuda
GARFIELD_TILE_PCG=1 GARFIELD_TILE_MG=1 ./comsol_mirror
ctest --output-on-failure
```

如果使用 Garfield++ 整体构建，开启 `GARFIELD_WITH_CUDA` 和 `GARFIELD_WITH_EXAMPLES`，可执行文件和输入文件在构建目录的 `Examples/ComsolCUDA` 中。两个测试需要可用的 NVIDIA GPU。

## 读懂主例子

1. `mesh.mphtxt` 是 24 个二次四面体组成的 1 mm × 1 mm 周期单元，气隙为 1 mm。上下各有 0.1 mm 的导体层。`dielectrics.dat` 将气体和固定电势导体的相对介电常数分别设为 1 和 10¹⁰。导入文件使用 mm，Garfield++ 调用使用 cm、ns、V 和 V/cm。
2. `field.txt` 是下板接地、上板 30 V 的电势。`anode.txt` 是上板置 1 V、下板接地的权重电势。调用 `SetBiasVoltage` 后在原电势上叠加 10 V 乘以权重电势。X 和 Y 的对面节点配对，例子也会在相邻单元取样检查周期性。
3. 每个单元在 z = 0.5 mm 处有 30 万个单价正离子。把均匀面电荷按两个三角形的边中点积分，周期合并后得到三个等量载荷。`UpdateSpaceCharge` 在 CPU 上沉积电荷，由 CUDA PCG 求解电势修正。每次调用传入当前完整电荷分布，传入空列表可恢复纯偏压场。
4. 这层电荷让上下半区的场分别偏移 ±σ/(2ε₀)，其中 σ 是面电荷密度。程序校验解析值后，将两侧实测场值传给 `CudaMicroscopicBatch`，在 Ar/CH₄ (90/10) 中漂移 1024 个初始电子，最长 100 ns。这里冻结离子分布，不追踪倍增次级电子。

典型输出如下，电子到达统计可能因运行环境而有差异。

```text
30 V: -300 V/cm
40 V: -400 V/cm
With ions: -427.143, -372.857 V/cm
At anode: 1024/1024
Mean arrival: 22.4813 ns
```

**换成真实三维网格时**，需要替换 `Gap`。只有这个横向均匀、分段恒定的模型可以用两个场值。非均匀场需在设备上按电子位置查询或插值三维电场，并在电荷更新后刷新设备数据。

## 镜像单元与多重网格

[mirror.cpp](mirror.cpp) 独立验证同一个面电荷问题。它用二维截面的局部刚度矩阵和交替翻转的节点编号拼接三个单元。修改 `copies` 即可改变数量。两端是零法向通量边界，上下板电势修正为零。每个节点的修正都与解析解比较，场修正应为 ±27.1427 V/cm。

主例子的周期配对由 `ComponentPoissonComsol3d` 在组装时完成，使用普通稀疏矩阵。镜像例子使用 `ComputeSharedCells`，启用上述两个环境变量后可在日志看到 `additive AMG` 和 `packed FP64 mirror cells`。这个小网格用于验证接口和数值，不能用来估算大型任务的加速比。
