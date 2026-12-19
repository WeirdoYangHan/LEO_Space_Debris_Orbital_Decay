# 考慮大氣阻力之低地球軌道太空垃圾軌道衰減模擬與數值積分方法比較

*Numerical Simulation of Low Earth Orbit Debris Decay under Atmospheric Drag and Comparison of Numerical Integration Methods*

**[開啟三維互動模擬](https://weirdoyanghan.github.io/LEO_Space_Debris_Orbital_Decay/)** · [觀看 MP4](https://weirdoyanghan.github.io/LEO_Space_Debris_Orbital_Decay/Decay_3D.mp4) · [Python 程式](lab/) · [實驗數據](lab/results/) · [研究圖表](lab/graphs/) · [下載完整專案 ZIP](https://github.com/WeirdoYangHan/LEO_Space_Debris_Orbital_Decay/archive/refs/heads/main.zip)

**同一塊太空碎片，只改變數值積分的步長，預測壽命會差多少？** 在本研究的基準條件下，RK4 採用 120 秒步長時，比高精度參考解提前約 **22.4 小時**抵達 120 km，將步長縮短至 30 秒後，差距縮小至 **3 分 58 秒**。

[![三維軌道衰減模擬的不同時刻，點圖開啟互動網頁](lab/graphs/frames.png)](https://weirdoyanghan.github.io/LEO_Space_Debris_Orbital_Decay/)

點圖開啟網頁，無須安裝 Python，先暫停並將時間軸拖到第 4.8 天附近，觀察 RK4 曲線何時停止，再拖到終點查看 DOP853 的結果，左圖呈現 DOP853 三維軌跡，右圖比較兩種方法的高度，播放速度只改變展示時間，網頁使用預先計算的資料。

## 研究設計

以高度 **250 km**、傾角 **51.6°** 的圓軌道為起點，設定彈道係數為 **50 kg/m²**，模型包含地球中心引力及相對共轉大氣的阻力，軌道壽命定義為首次向下通過 **120 km** 所需的時間，此門檻用於比較數值方法，無法據此預測碎片落地時間。

- **數值方法**　固定物理模型，比較 Euler、RK2、Split-Verlet、RK4、RK45 與 DOP853，分別評估 24 小時後的位置誤差及抵達門檻的時間偏差。
- **大氣模型**　採用高精度 DOP853，比較固定密度、分段指數密度與 NRLMSIS 2.0 平均密度剖面。
- **驗證**　以無阻力圓軌道解析解檢查誤差，並在有阻力時核對機械能變化及阻力功。

## 步長如何影響結果？

分段指數大氣下，高精度 DOP853 的參考壽命為 **5.714966 天**，下表的提前量與位置誤差均以同一參考解計算。

| RK4 固定步長 | 抵達 120 km 的時間 | 提前量 | 24 小時後位置誤差 |
|---:|---:|---:|---:|
| 120 s | 4.781749 天 | 80,629.89 s | 130,344.36 m |
| 60 s | 5.663100 天 | 4,481.15 s | 6,575.49 m |
| 30 s | 5.712207 天 | 238.30 s | 364.52 m |
| 15 s | 5.714808 天 | 13.64 s | 22.33 m |

若目標是將壽命相對誤差控制在 0.1% 以內，30 秒步長已符合要求，若同時要求一天後的位置誤差小於 100 m，表中只有 15 秒步長符合。選擇步長時，應先決定要預測的物理量。

[六種方法完整結果](lab/results/bench.csv) · [步長與大氣模型交叉比較](lab/results/cross.csv) · [固定一天的計時資料](lab/results/timing.csv)

## 大氣密度的影響有多大？

![不同大氣密度假設下的軌道高度變化](lab/graphs/model.png)

將分段指數模型改為 NRLMSIS 2.0 平均剖面後，參考壽命由 **5.715 天**增加至 **6.078 天**，相差約 **8.71 小時**，這個差距大於 RK4 步長 30 秒時約 4 分鐘的積分偏差，縮短步長可以減少數值誤差，但無法決定哪一種密度假設更接近真實大氣。

[大氣模型結果](lab/results/models.csv) · [密度剖面](lab/results/density_msis.csv) · [能量收支](lab/results/energy.csv)

<details>
<summary>查看研究流程圖</summary>

![研究流程](lab/graphs/flow.png)

</details>

## 如何重現實驗

下載 ZIP 並解壓縮，只想離線觀看動畫時，直接用瀏覽器開啟 `docs/index.html`，要重算結果時，請先保留一份原始資料，再用 VS Code 開啟 `lab` 資料夾，下列指令均從該資料夾執行，重跑會覆寫同名數據、圖表及互動網頁。

建議使用 Python 3.12，原測試環境 Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0、Matplotlib 3.10.8、pymsis 0.13.0，安裝後的模擬不需連線。

macOS

    python3 -m venv .venv
    .venv/bin/python -m pip install -r requirements.txt
    .venv/bin/python run_all.py
    .venv/bin/python timing.py
    .venv/bin/python plots.py

Windows PowerShell

    py -3.12 -m venv .venv
    .\.venv\Scripts\python.exe -m pip install -r requirements.txt
    .\.venv\Scripts\python.exe run_all.py
    .\.venv\Scripts\python.exe timing.py
    .\.venv\Scripts\python.exe plots.py

run_all.py 按順序執行下面九個程式，終端機顯示係數與自我檢查結果，單獨執行各項時須保留前面的 results，MP4 是預錄示範，重跑不會自動更新。改變起始條件後，需同步調整圖軸、動畫文字及 check.py 內的預期結果。

## 程式與數據索引

1. orbit_lab.py 為第一版二維靜止大氣，compare.csv 的 drag=0 對照解析解，1 對照 DOP853，最大位置誤差取自每 120 秒共同取樣，trajectory、lifetime、crossing 為參考軌跡、物理參數、RK4 過境時間，此處高度超出密度表時使用端點，只用於展示低階失效。
2. analysis2.py 讀取第一版的重力函式，order.csv 最後兩組步長的 log2 誤差比估計收斂階數，long.csv 為 100 圈最大相對能量及角動量誤差。
3. model.py 定義三維運動、參考積分器和密度表，sweep.py 建置 density_msis.csv，輸出三種大氣的 models.csv，以及 table、constant、msis 三份參考軌跡，位置 m、速度 m/s、高度 m、密度 kg/m³，fit.csv 包含 30 組共轉資料，is_test=1 的高度僅驗證，error_pct 為公式相對模擬的偏差。
4. benchmark.py 從相同初始條件比較六種方法，bench.csv 的 step_or_rtol 對固定步長為秒，對自適應法為相對容許值，時間誤差為正代表晚到，above400 為越過 400 km，timeout 為八天內未到，空白不代表零，wall_s 為單次本機時間，包含取樣開銷，失敗組不可據此排名，inclination.csv 的 w 為共轉角速度 rad/s。
5. cross.py 逐一將分段、MSIS、固定密度搭配四種 RK4 步長，各對照相同大氣的參考解，最多積分 30 天。cross.csv 的 pct 為有號百分比，另有高精度 RK45 與 DOP853 的事件時間差。
6. energy.py 以第七個狀態積分單位質量阻力功，energy.csv 的 residual_Jkg 為機械能變化減去阻力功。
7. figures.py 繪製剖面、交叉測試及回歸圖。
8. viewer.py 重建專案根目錄下的 docs/index.html。
9. check.py 檢查時間序列、軌跡與半徑、終止高度、表格一致性、測試切分與步長門檻。

## 延伸實驗

先比較 results/crossing.csv 和 results/bench.csv 中 RK4 30 秒的壽命，回到 inclination.csv，固定傾角後改變 w，觀察大氣共轉的效果，再看 results/energy.csv，驗算 (Δε−W)/|W|，注意 ratio_pct 存的是絕對值乘 100，最後只用 fit.csv 中測試組的 error_pct 取絕對值再平均，即可重算 MAPE，所有壽命都只指首次向下到達 120 km，沒有預測落地或真實特定碎片的再入時刻。

## 論文補充實驗

主程式跑完後依序執行 timing.py 和 plots.py，前者會另以固定一天做暖機與五輪計時，結果在 results/timing.csv，摘要在終端機，後者從 CSV 製作 graphs 內九張論文圖，中文標籤採 Noto Sans CJK JP，可替換為系統已裝的繁體字型，論文表內時間是原始五輪的統計，重跑時單機計時正常會有差異。
