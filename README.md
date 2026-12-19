# 考慮大氣阻力之低地球軌道太空垃圾軌道衰減模擬與數值積分方法比較

**Low Earth Orbit Debris Decay under Atmospheric Drag**

本研究以 250 km 圓軌道為起點，比較數值積分誤差與大氣密度假設對軌道壽命的影響，分段指數大氣下，DOP853 參考解約在 5.715 天後首次向下通過 120 km。

## 互動展示

點選本專案 About 欄的網站連結，或從 Code 選單下載 ZIP 並解壓縮，使用瀏覽器開啟 `docs/index.html`，可播放、暫停、拖曳時間軸、改變播放速度或切換視角，動畫播放已計算的軌跡，參數實驗使用 Python。

[程式碼](lab/) · [CSV 數據](lab/results/) · [論文圖表](lab/graphs/) · [MP4 影片](docs/Decay_3D.mp4) · [大氣模型結果](lab/results/models.csv)

左側為投影後的 DOP853 三維軌跡，右側為高度比較，圖上兩條線各自停在 120 km，MP4 是同一網頁的錄影片段，HTML 動畫使用 120 秒軌跡取樣及三次 Hermite 內插，RK4 高度線性內插，末段的事件時間使用積分結果。

## 在 VS Code 重現

解壓縮後在 VS Code 開啟 lab 資料夾，在該目錄開啟終端機，原測試環境 Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0、Matplotlib 3.10.8、pymsis 0.13.0，安裝後的模擬不需連線，重跑會覆寫同名 CSV、圖和互動頁面，保留原始 ZIP。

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

run_all.py 按順序執行下面九個程式，終端機顯示係數與自我檢查結果，單獨執行各項時須保留前面的 results，MP4 是預錄示範，重跑不會自動更新，改變起始條件後，需同步調整圖軸、動畫文字及 check.py 內的預期結果。

## 如何讀取程式與 CSV

1. orbit_lab.py 為第一版二維靜止大氣，compare.csv 的 drag=0 對照解析解，1 對照 DOP853，最大位置誤差取自每 120 秒共同取樣，trajectory、lifetime、crossing 為參考軌跡、物理參數、RK4 過境時間，此處高度超出密度表時使用端點，只用於展示低階失效。
2. analysis2.py 讀取第一版的重力函式，order.csv 最後兩組步長的 log2 誤差比估計收斂階數，long.csv 為 100 圈最大相對能量及角動量誤差。
3. model.py 定義三維運動、參考積分器和密度表，sweep.py 建置 density_msis.csv，輸出三種大氣的 models.csv，以及 table、constant、msis 三份參考軌跡。位置 m、速度 m/s、高度 m、密度 kg/m³，fit.csv 包含 30 組共轉資料，is_test=1 的高度僅驗證，error_pct 為公式相對模擬的偏差。
4. benchmark.py 從相同初始條件比較六種方法，bench.csv 的 step_or_rtol 對固定步長為秒，對自適應法為相對容許值，時間誤差為正代表晚到，above400 為越過 400 km，timeout 為八天內未到，空白不代表零，wall_s 為單次本機時間，包含取樣開銷，失敗組不可據此排名，inclination.csv 的 w 為共轉角速度 rad/s。
5. cross.py 逐一將分段、MSIS、固定密度搭配四種 RK4 步長，各對照相同大氣的參考解，最多積分 30 天，cross.csv 的 pct 為有號百分比，另有高精度 RK45 與 DOP853 的事件時間差，
6. energy.py 以第七個狀態積分單位質量阻力功，energy.csv 的 residual_Jkg 為機械能變化減去阻力功。
7. figures.py 繪製剖面、交叉測試及回歸圖。
8. viewer.py 重建專案根目錄下的 docs/index.html。
9. check.py 檢查時間序列、軌跡與半徑、終止高度、表格一致性、測試切分與步長門檻。

## 自學步驟

先比較 results/crossing.csv 和 results/bench.csv 中 RK4 30 秒的壽命，回到 inclination.csv，固定傾角後改變 w，觀察大氣共轉的效果，再看 results/energy.csv，驗算 (Δε−W)/|W|，注意 ratio_pct 存的是絕對值乘 100，最後只用 fit.csv 中測試組的 error_pct 取絕對值再平均，即可重算 MAPE，所有壽命都只指首次向下到達 120 km，沒有預測落地或真實特定碎片的再入時刻。

## 論文補充實驗

主程式跑完後依序執行 timing.py 和 plots.py，前者會另以固定一天做暖機與五輪計時，結果在 results/timing.csv，摘要在終端機，後者從 CSV 製作 graphs 內九張論文圖，中文標籤採 Noto Sans CJK JP，可替換為系統已裝的繁體字型，論文表內時間是原始五輪的統計，重跑時單機計時正常會有差異。
