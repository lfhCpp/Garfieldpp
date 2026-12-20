# COMSOL 周期单元中的空间电荷与 CUDA 电子漂移

从 [drift.cpp](drift.cpp) 开始。只需要一个 C++17 编译器、CMake 和装有 `MicroscopicDrift.hh` 的新版 Garfield++。示例工程只启用 CXX，不编译 CUDA 源文件。启用 GPU 时，Garfield++ 库本身需预先用 CUDA 构建，并且运行环境要有可用的 NVIDIA GPU 和相应运行库。示例包含手工生成的 COMSOL 格式数据，无需安装 COMSOL。

```cpp
MicroscopicDrift drift(gas, field);
drift.SetUseCuda(useGpu);
auto electrons = drift.DriftElectrons(1024, {.03, .02, .01}, .1, 100.);
```

把主程序中的 `useGpu` 改成 `false` 即可同时切换泊松求解和漂移到 CPU。也可以分别设置 `opt.useCuda` 和 `drift.SetUseCuda(...)`。漂移的四个参数依次为电子数、起点（cm）、初始能量（eV）和结束时间（ns）。可选第五个参数指定第一个随机数流编号。默认每批从 0 开始，做独立批次时应分配不重叠的编号。

对于不同起点或能量，先构造种子数组，结果会按输入顺序写回。

```cpp
std::vector<MicroscopicBatch::Electron> particles;
particles.push_back(MicroscopicBatch::Seed({.01, .02, .03}, .2, 0));
particles.push_back(MicroscopicBatch::Seed({.04, .02, .01}, .1, 1));
drift.DriftElectrons(particles, 100.);
```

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

如果使用 Garfield++ 整体构建，开启 `GARFIELD_WITH_CUDA` 和 `GARFIELD_WITH_EXAMPLES`，可执行文件和输入文件在构建目录的 `Examples/ComsolCUDA` 中。三项测试需要可用的 NVIDIA GPU。

## 读懂主例子

1. `mesh.mphtxt` 是 24 个二次四面体组成的 1 mm × 1 mm 周期单元，气隙为 1 mm。上下各有 0.1 mm 的导体层。`dielectrics.dat` 将气体和固定电势导体的相对介电常数分别设为 1 和 10¹⁰。导入文件使用 mm，Garfield++ 调用使用 cm、ns、V 和 V/cm。
2. `field.txt` 是下板接地、上板 30 V 的电势。`anode.txt` 是上板置 1 V、下板接地的权重电势。调用 `SetBiasVoltage` 后在原电势上叠加 10 V 乘以权重电势。X 和 Y 的对面节点配对，例子也会在相邻单元取样检查周期性。
3. 每个单元在 z = 0.5 mm 处有 30 万个单价正离子。把均匀面电荷按两个三角形的边中点积分，周期合并后得到三个等量载荷。`UpdateSpaceCharge` 在 CPU 上沉积电荷，由 CUDA PCG 求解电势修正。每次调用传入当前完整电荷分布，传入空列表可恢复纯偏压场。
4. 这层电荷让上下半区的场分别偏移 ±σ/(2ε₀)，其中 σ 是面电荷密度。程序直接在更新后的三维电场中漂移 1024 个初始电子，最长 100 ns。每批漂移期间场保持不变。[check.cpp](check.cpp) 校验解析解、相邻周期单元、偏压变化、加电荷和清空电荷，并在同一对象上切回 CPU。

典型输出如下，电子到达统计可能因运行环境而有差异。

```text
30 V: -300 V/cm
40 V: -400 V/cm
With ions: -427.143, -372.857 V/cm
At anode: 1024/1024, mean arrival: 22.4813 ns
```

## 换用自己的网格

`opt.meshFile`、`opt.materialFile`、`opt.biasFieldFile` 和 `opt.unit` 控制网格、材料、偏压电势和长度单位。替换权重电势、周期边界、离子分布和电子起点后，还需按实际几何修改阳极收集判据。示例中的两个采样值只用于打印，不参与电子输运。

GPU 端复用气体碰撞表、二次四面体网格和空间索引，每批开始时读取当前节点电势。在每个电子位置查找单元并用二次形函数计算电场。支持单一漂移气体、平移周期和镜像周期，不支持轴向周期、旋转对称、磁场或次级电子追踪。气体和电场对象要比漂移对象存活得更久。改变气体、网格或周期性时需重新创建漂移对象。只改偏压或更新空间电荷时可直接再次调用 `DriftElectrons`。CPU 和 GPU 的随机数消耗顺序可能不同。

## 镜像单元与多重网格

[mirror.cpp](mirror.cpp) 独立验证同一个面电荷问题。它用二维截面的局部刚度矩阵和交替翻转的节点编号拼接三个单元。修改 `copies` 即可改变数量。两端是零法向通量边界，上下板电势修正为零。每个节点的修正都与解析解比较，场修正应为 ±27.1427 V/cm。

主例子的周期配对由 `ComponentPoissonComsol3d` 在组装时完成，使用普通稀疏矩阵。镜像例子使用 `ComputeSharedCells`，启用上述两个环境变量后可在日志看到 `additive AMG` 和 `packed FP64 mirror cells`。这个小网格用于验证接口和数值，不能用来估算大型任务的加速比。

## 多单元电势和级联输运

若每个镜像单元有独立的空间电荷修正，使用 `Garfield/SharedCellDrift.hh`。它适用于矩形气体体积、沿 X 方向镜像拼接、沿 Y 方向周期重复的二次四面体网格，可包含一层平行于 Y 轴的等距栅丝。端面和栅丝对光子不透明。普通单元的 COMSOL 电场仍可直接传给 `MicroscopicDrift`。

下面假设已有 `MirrorMesh mesh`、单元偏压电势 `bias`、共享节点修正电势 `delta` 和初始轨迹 `seeds`。

```cpp
using Drift = Garfield::SharedCellDrift;
Drift drift(gas, std::move(mesh), Drift::Mode::Cascade);
drift.SetUseCuda(true);
drift.UpdateField(bias, delta);
auto tracks = drift.Transport(seeds);
```

- `mesh.geometry` 使用 cm，局部 x、y 从零起算。每列宽度和每层高度均为 `pitch`，`xMax = columns * pitch`。Y 方向可用一层镜像复用或两层独立修正。无栅丝时设 `wireRadius = 0`。
- `nodes` 和 `tet` 为单个局部网格，节点采用 Garfield 顺序，邻居编号缺失时填 −1。`tree` 是气体单元的前序包围盒树，内部节点的 `element` 为 −1，`skip` 指向子树结束后的下标。`map` 按层、列、局部节点依次展开，与 `ComputeSharedCells` 使用相同的自由度编号。固定节点填 −1。
- `bias` 长度等于单元节点数，`delta` 长度等于全局自由度数，单位均为 V。每个快照调用一次 `UpdateField`。气体表和网格在多次调用之间保留。切换到 CPU 时仍使用当前快照。
- 只漂移初级电子时选 `Mode::Primary`，调用 `drift.DriftElectrons(electrons, end)`。完整级联使用 `Mode::Cascade`、`MicroscopicCascade::Tracks` 和 `Transport`。两个模式使用的碰撞表配置不同。
