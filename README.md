# GPS MATLAB 仿真工程说明书

这个项目像一个可以拆开看的 GPS 小剧场：前半场是“卫星怎么把信息唱出来”，后半场是“接收机怎么在一堆噪声里把它听懂，再反推出自己在哪儿”。

工程使用 MATLAB 搭了一条比较完整的教学型链路，主线如下：

`信号生成 -> 信道传播 -> 捕获 -> 跟踪 -> 导航电文解码 -> 观测量生成 -> 大气改正 -> 定位解算 -> 完整性监测`

如果只想抓住主脉络，优先看这三个入口脚本：

- `stage1_integration.m`：看信号怎么造出来、怎么过信道、怎么被粗捕获。
- `stage2_integration.m`：看接收机怎样从“听见”走到“跟住”，再把导航电文解出来。
- `stage3_integration.m`：看一条完整链路怎样从射频样本一路走到最终经纬度结果。

## 一图看懂：GPS 定位这趟旅程

### 1. 从编码、调制、发射到接收、解调

```mermaid
flowchart LR
    A["导航电文 / 星历<br/>generate_nav_message"] --> B["PRN C/A 码<br/>generate_ca_code"]
    B --> C["扩频<br/>导航比特 × C/A 码"]
    C --> D["BPSK 调制到中频<br/>generate_gps_signal"]
    D --> E["多星信号叠加"]
    E --> F["传播信道<br/>时延 / 多普勒 / 噪声 / 多径<br/>channel_model"]
    F --> G["接收机中频采样<br/>rx_signal"]
    G --> H["捕获<br/>码相位 + 多普勒搜索"]
    H --> I["跟踪<br/>DLL + PLL / Costas"]
    I --> J["位同步 / 帧同步 / 子帧提取"]
    J --> K["导航电文解码<br/>恢复星历和时钟参数"]
    K --> L["计算发射时刻 / 卫星钟差 / 卫星位置"]
    L --> M["生成伪距观测量"]
    M --> N["电离层 / 对流层改正"]
    N --> O["LS / WLS / EKF 定位"]
    O --> P["RAIM 完整性监测"]
    P --> Q["输出位置 / 速度 / 钟差 / 完整性结果"]
```

### 2. 把这条链路说得更形象一点

可以把整个过程想成这样：

1. 卫星先把“我是谁、我现在在哪、钟快了还是慢了”写进导航电文里。
2. 然后给每颗卫星配一把独一无二的“口音”也就是 PRN C/A 码，让多个卫星能在同一频段同时说话而不至于完全打架。
3. 导航电文被 C/A 码扩频后，再做 BPSK 调制，形成可以发射的 GPS L1 C/A 信号。
4. 信号飞到接收机路上，会被传播时延拖住脚步，会被多普勒拽歪频率，也会被噪声和多径掺一脚。
5. 接收机第一件事不是马上解码，而是先“认人”。
6. 捕获模块负责在二维搜索平面里找出“这是谁的码、落在哪个码相位、频偏大概多少”。
7. 跟踪模块接手以后，就像把镜头从模糊拉到清晰，用 DLL 盯住码相位，用 PLL 或 Costas 环盯住载波相位和频率。
8. 跟稳以后，Prompt 支路的相关输出里就藏着导航比特，可以继续做位同步、帧同步和子帧解码。
9. 解出星历和卫星钟参数后，接收机才真正拥有“算位置的地图”和“校时间的尺子”。
10. 再结合传播时间生成伪距，叠加电离层和对流层改正，最后通过 LS、WLS 或 EKF 解出接收机位置与钟差。
11. 如果还要更稳妥，RAIM 模块会像个值班员，继续盯着观测是否离谱，给出完整性判断和保护水平。

### 3. 代码里各阶段对应到哪里

- 发射端信号生成：`signal_gen/`
- 信道传播与频谱观察：`channel/`
- 粗捕获：`acquisition/` 与 `channel/coarse_acquisition.m`
- 精跟踪：`tracking/`
- 位同步、帧同步、导航电文解码：`decoding/`
- 伪距和观测量：`measurement/`
- 电离层、对流层改正：`corrections/`
- LS / WLS / EKF 定位：`positioning/`
- RAIM 完整性监测：`integrity/`
- 坐标系变换：`utils/`

## 工程目录结构总览

下面这棵树尽量把当前仓库里的每个文件都点清楚，方便按图索骥。

```text
gps_sim/
├─ README.md                                   项目中文说明书，介绍整体链路、目录与运行方式
├─ stage1_integration.m                        第一阶段集成演示：生成信号、过信道、看频谱、做粗捕获
├─ stage2_integration.m                        第二阶段集成演示：捕获、跟踪、同步、导航电文解码
├─ stage3_integration.m                        第三阶段总集成：从射频样本一路跑到定位结果与报告
│
├─ acquisition/                               捕获模块，负责“先认出是哪颗星”
│  ├─ acquisition.m                           单颗卫星捕获，执行码相位与多普勒二维搜索
│  ├─ acquisition_all.m                       批量捕获，面向多 PRN 一次性搜索
│  └─ test_acquisition.m                      捕获模块测试脚本
│
├─ channel/                                   信道与接收前端辅助模块，负责“让信号变得更像真实世界”
│  ├─ channel_model.m                         统一信道模型，加入时延、多普勒、噪声、多径等影响
│  ├─ coarse_acquisition.m                    粗捕获工具，常用于阶段演示中的相关峰搜索
│  ├─ compute_spectrum_db.m                   计算频谱幅度，方便观察 TX/RX 频域形态
│  ├─ fractional_delay_signal.m               分数延迟处理，让传播时延不只停留在整数采样点
│  └─ test_channel.m                          信道模块测试脚本
│
├─ corrections/                               传播误差改正模块，负责“给伪距做天气预报”
│  ├─ apply_atmospheric_corrections.m         对观测量统一施加大气层改正
│  ├─ compute_elevation_azimuth.m             计算卫星相对接收机的高度角与方位角
│  ├─ klobuchar_correction.m                  Klobuchar 电离层改正模型
│  ├─ saastamoinen_correction.m               Saastamoinen 对流层改正模型
│  └─ test_atmospheric.m                      大气改正模块测试脚本
│
├─ decoding/                                  导航电文解码模块，负责“把卫星说的话翻译成人话”
│  ├─ bits_to_signed.m                        无符号比特转有符号数，供字段解码使用
│  ├─ bits_to_unsigned.m                      比特序列转无符号整数
│  ├─ bit_synchronization.m                   位同步，找准导航比特边界
│  ├─ decode_how_fields.m                     解 HOW 字段，恢复 TOW 等关键时间信息
│  ├─ decode_navigation_message.m             解码子帧 1/2/3 并拼成完整星历结构
│  ├─ decode_subframe1.m                      解码子帧 1，主要含钟差与健康状态等信息
│  ├─ decode_subframe2.m                      解码子帧 2，主要含部分轨道参数
│  ├─ decode_subframe3.m                      解码子帧 3，补齐剩余轨道参数
│  ├─ demodulate_bits.m                       从跟踪结果中解调出导航比特
│  ├─ extract_subframes.m                     从连续比特流里切出 300 bit 子帧
│  ├─ frame_synchronization.m                 帧同步，寻找前导码与子帧起点
│  ├─ test_bit_sync.m                         位同步测试脚本
│  └─ test_decode.m                           导航电文解码测试脚本
│
├─ integrity/                                 完整性监测模块，负责“结果不仅要算出来，还要站得住”
│  ├─ compute_protection_levels.m             计算保护水平，用于量化风险边界
│  ├─ raim_detection.m                        RAIM 检测，判断观测中是否存在异常
│  ├─ raim_identification.m                   RAIM 识别，尝试定位哪颗卫星或哪条观测可疑
│  └─ test_raim.m                             RAIM 模块测试脚本
│
├─ measurement/                               观测量生成模块，负责“把时间差翻译成距离感”
│  ├─ compute_pseudorange.m                   根据接收时刻、发射时刻和钟差计算伪距
│  ├─ compute_transmit_time.m                 从跟踪结果反推信号发射时刻
│  ├─ generate_observations.m                 汇总多颗卫星观测，形成定位所需输入
│  ├─ satellite_clock_correction.m            卫星钟差改正模型
│  └─ test_pseudorange.m                      伪距与观测量模块测试脚本
│
├─ positioning/                               定位解算模块，负责“把多条距离弧线拧成一个坐标点”
│  ├─ compute_dop.m                           计算 GDOP/PDOP/HDOP/VDOP/TDOP
│  ├─ ekf_init.m                              EKF 初始化
│  ├─ ekf_predict.m                           EKF 预测步
│  ├─ ekf_update.m                            EKF 更新步
│  ├─ ls_iteration.m                          最小二乘单次迭代核心
│  ├─ ls_position.m                           标准最小二乘定位
│  ├─ ls_position_weighted.m                  加权最小二乘定位
│  ├─ run_ekf.m                               运行整条 EKF 轨迹估计流程
│  ├─ test_ekf.m                              EKF 模块测试脚本
│  └─ test_positioning.m                      定位模块测试脚本
│
├─ results/                                   结果产物目录，负责“把仿真跑出来的东西落地保存”
│  ├─ results.mat                             Stage 3 主要结果打包文件
│  ├─ stage2_report.txt                       Stage 2 文本报告
│  ├─ stage2_state.mat                        Stage 2 中间状态保存文件
│  ├─ stage3_overview.png                     Stage 3 总览图
│  └─ stage3_report.txt                       Stage 3 文本报告
│
├─ signal_gen/                                发射端信号生成模块，负责“让卫星开口说话”
│  ├─ default_ephemeris.m                     生成默认星历参数，方便教学与仿真起步
│  ├─ generate_ca_code.m                      生成 GPS L1 C/A 伪随机码
│  ├─ generate_ca_code_sampled.m              将 C/A 码按采样率展开成采样序列
│  ├─ generate_gps_signal.m                   生成多卫星 GPS L1 C/A 中频信号
│  ├─ generate_nav_message.m                  生成导航电文比特流
│  ├─ satellite_position.m                    根据星历计算卫星位置与速度
│  ├─ test_ca_code.m                          C/A 码生成测试脚本
│  ├─ test_orbit.m                            轨道与卫星位置计算测试脚本
│  └─ test_signal_gen.m                       信号生成模块测试脚本
│
├─ tracking/                                  跟踪模块，负责“把已经认出来的卫星盯紧不放”
│  ├─ loop_filter_coef.m                      DLL/PLL 环路滤波器参数计算
│  ├─ test_tracking.m                         跟踪模块测试脚本
│  ├─ tracking.m                              单颗卫星跟踪，输出 E/P/L 与环路状态
│  └─ tracking_all.m                          多颗卫星批量跟踪
│
└─ utils/                                     通用坐标与几何工具
   ├─ ecef_to_enu.m                           ECEF 转 ENU 局部坐标
   ├─ ecef_to_enu_matrix.m                    构造 ECEF 到 ENU 的旋转矩阵
   ├─ ecef_to_lla.m                           ECEF 转经纬高
   └─ lla_to_ecef.m                           经纬高转 ECEF
```

## 三个集成脚本各自负责什么

### `stage1_integration.m`

这一阶段像“开场热身”：

- 生成多颗卫星的 C/A 码与中频合成信号。
- 让信号穿过统一信道模型。
- 观察发射端和接收端的频谱变化。
- 对目标 PRN 做粗捕获，看到码相位和多普勒相关峰。

适合用来理解“为什么捕获是二维搜索”，以及“真实接收信号为什么不像课本里那么干净”。

### `stage2_integration.m`

这一阶段像“接收机终于开始听懂话了”：

- 长时长生成射频信号并分块处理。
- 对 32 个 PRN 做统一捕获。
- 对目标卫星做跟踪，锁定码环和载波环。
- 从跟踪输出中做位同步、帧同步、子帧提取和导航电文解码。

适合用来看“从相关峰到星历恢复”这一段最接近接收机内核的流程。

### `stage3_integration.m`

这一阶段是全剧终章，也是最完整的一条主线：

- 先生成接收机真值、可见星和各历元参考场景。
- 再合成 GPS 信号并通过信道。
- 然后完成捕获、跟踪、解码，形成前端处理结果。
- 接着生成伪距观测并做大气改正。
- 最后使用 LS、WLS、EKF 进行定位，并输出报告、图像和 MAT 文件。

如果你只打算运行一个脚本，通常就跑它。

## 代码里的核心信号链，对应到具体函数

### 发射端

在 `signal_gen/generate_gps_signal.m` 里，单颗卫星的信号大致按照下面的思路生成：

`导航比特 -> PRN C/A 码 -> 数据与码相乘完成扩频 -> 加入多普勒后的载波调制 -> 多星叠加 -> 可选加噪`

它本质上实现的是一个教学型的 GPS L1 C/A 中频信号合成器。

### 接收端前半段：捕获

在 `acquisition/acquisition.m` 里，接收机会：

- 对本地 C/A 码做采样展开。
- 在多个多普勒频点上逐个下变频。
- 用 PCPS 思想做频域相关。
- 在二维相关图里寻找最大峰和次峰。
- 估计 `码相位 + 多普勒 + 峰值比`，据此判断是否成功捕获。

这一段可以理解成：“先把人从人群里认出来，再决定值不值得继续跟”。

### 接收端中段：跟踪

在 `tracking/tracking.m` 里，接收机会：

- 根据捕获结果初始化本地码和本地载波。
- 生成 Early / Prompt / Late 三路本地码。
- 对输入信号做相关累积。
- 用 DLL 调整码频率，用 PLL/Costas 调整载波频率与相位。
- 输出 `I_E / I_P / I_L / Q_E / Q_P / Q_L` 等关键量。

这一步是接收机的“稳定器”。没有它，后面的比特解调就会像拿着晃动的望远镜读报纸。

### 接收端后半段：解码与定位

后端主线大致如下：

`I_P 输出 -> demodulate_bits -> bit_synchronization -> frame_synchronization -> extract_subframes -> decode_navigation_message -> generate_observations -> apply_atmospheric_corrections -> ls_position / ls_position_weighted / run_ekf`

也就是说，真正的经纬度结果不是突然冒出来的，而是一路从“相位稳定的相关输出”慢慢磨出来的。

## 如何运行

在 MATLAB 中进入工程目录后，可以这样跑：

```matlab
cd('C:\Users\Administrator\Desktop\gps_principle\gps_sim');

run('stage1_integration.m');   % 看信号、频谱和粗捕获
run('stage2_integration.m');   % 看捕获、跟踪和导航电文解码
run('stage3_integration.m');   % 看完整 GPS 接收机链路
```

## 可选环境变量

为了避免一次性生成超大规模数据，`stage2` 和 `stage3` 都支持通过环境变量调节执行规模：

- `STAGE2_EXEC_FS`：Stage 2 执行采样率
- `STAGE2_EXEC_FIF`：Stage 2 执行中频
- `STAGE2_DURATION_S`：Stage 2 总时长
- `STAGE2_CHUNK_S`：Stage 2 分块时长
- `STAGE2_SKIP_FIGURES=1`：Stage 2 跳过绘图
- `STAGE3_EXEC_FS`：Stage 3 执行采样率
- `STAGE3_EXEC_FIF`：Stage 3 执行中频
- `STAGE3_DURATION_S`：Stage 3 总时长
- `STAGE3_CHUNK_S`：Stage 3 分块时长
- `STAGE3_NUM_EPOCHS`：Stage 3 定位历元数
- `STAGE3_SKIP_FIGURES=1`：Stage 3 跳过绘图

## 结果文件会落到哪里

成功运行后，主要结果会写进 `results/`：

- `stage2_report.txt`：Stage 2 处理报告
- `stage2_state.mat`：Stage 2 中间状态快照
- `stage3_report.txt`：Stage 3 总报告
- `stage3_overview.png`：Stage 3 可视化总览
- `results.mat`：Stage 3 主要结果数据包
