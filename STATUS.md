# BCI 車競賽：SSVEP 進度報告（2026-12-07）

## 摘要
第一次錄製確認有 SSVEP，但訊號偏弱：三分類準確率最高 **79%**（只用 O1/O2/Pz，1.5 秒 window），還沒達到 80% 的目標。程式已完成並放在這個 repo，**還沒接車**。下一步是錄三組不同頻率來比較，結果決定我們繼續做 EEG-only，還是改成 hybrid。

## 目標與策略
比賽 12/18，報告 12/25 截止。評分時，同一個 checkpoint 下，純 EEG 比 hybrid 高一級：

| Checkpoint | EEG-only | Hybrid |
|---|---|---|
| 1 | C（60） | D（50） |
| 2 | B（75） | C（60） |
| 3 | **A（95）** | B（75） |

- **主方案：SSVEP。** 螢幕上三個方塊用不同頻率閃爍，看哪個就往哪走。不需要訓練資料、天生就是三分類，而且算純 EEG，有機會拿 A。
- **備案：hybrid。** Fp1/Fp2 收到的眼動訊號很強，可以用「眼睛往左看或往右看」來轉彎。分數低一級，但應該穩定很多。

## 方法
1. **刺激**：三個方塊，LEFT 12 Hz、FORWARD 10 Hz、RIGHT 15 Hz（`--freqs` 可以改）。黑白方波，閃爍時間以系統時鐘計算，不依賴螢幕 fps 是否剛好穩定。
2. **資料擷取**：Cygnus 透過 LSL 串流，1000 Hz，共 14 個 channel，我們用前 8 個 EEG channel。
3. **前處理**：去除直流成分 → 6–50 Hz 帶通濾波 → 60 Hz notch → 降取樣到 250 Hz。每個 window 會多帶 1 秒的歷史資料一起濾波，減少濾波器的邊緣效應。
4. **分類**：CCA。把 EEG 和每個頻率的 sin/cos 參考訊號（含 3 個諧波）算相關係數，最高的那個頻率就是答案。
5. **即時判斷**：每 0.25 秒用最近 2 秒的資料判斷一次，再取最近 3 次的多數決。
6. **控制（還沒做）**：預定沒有轉彎指令時直走，偵測到 LEFT 或 RIGHT 才轉彎。

試過 TRCA（用自己的資料學模板），效果比 CCA 差（45–60%），原因是每類只有 7 個訓練 trial，而且目前每個 trial 開始時沒有重設閃爍相位。所以先用 CCA。

## 程式碼
完全獨立，不依賴助教的 reference code。

| 檔案 | 用途 |
|---|---|
| `eeg_stream.py` | LSL 接收器，加上 `--list`（列出 stream）和 `--monitor`（即時訊號品質） |
| `ssvep_test.py` | 閃爍 GUI、即時 CCA 分類、提示式測試與準確率分析 |
| `recordings/` | 每次測試存下的原始資料（`.npz`） |
| `README.md` | 安裝方式與完整指令 |

```powershell
uv venv .venv --python 3.13
.venv\Scripts\Activate.ps1            # Mac: source .venv/bin/activate
uv pip install -r requirements.txt
python ssvep_test.py --mock-eeg       # 不用設備先試：滑鼠移到方塊上 = 看那個方塊
python ssvep_test.py --analyze recordings/ssvep_XXXX.npz   # 重新分析已存的資料
```
按鍵：`SPACE` 開始測試、`F` 全螢幕、`ESC` 離開。左下角會顯示 fps 和掉幀數。

## 第一次測試結果（2026-12-07）
條件：每類 8 個 trial 加 8 個 rest，每個 trial 4 秒，電極是頭戴裝置的預設位置。

**準確率**（隨機猜是 33%；目標 ≥ 80%）：

| Window | 全部 8 channel | 只用 O1, O2, Pz |
|---|---|---|
| 0.5 s | 54% | 46% |
| 1.0 s | 42% | 46% |
| 1.5 s | 75% | **79%** |
| 2.0 s | 67% | 75% |
| 3.0 s | 71% | 71% |

只有 24 個 target trial，每個數字大約有 ±9% 的誤差，所以兩種 channel 組合的差別還不能確定。

**有 SSVEP，但很弱。** 下表是每個頻率的 SNR（O1/O2/Pz 平均）。每一列最高的都是該方向自己的頻率，但只比背景高 1.3–1.6 倍：

| 看的方塊 | 12 Hz | 10 Hz | 15 Hz |
|---|---|---|---|
| LEFT（12 Hz） | **1.31** | 1.14 | 0.59 |
| FORWARD（10 Hz） | 0.70 | **1.39** | 1.13 |
| RIGHT（15 Hz） | 0.80 | 1.22 | **1.63** |
| REST | 1.38 | 1.06 | 0.90 |

其他發現：
- **電極位置是主要問題。** 8 個 channel 是 Fp1, Fp2, T7, T8, O1, O2, Fz, Pz，只有 O1、O2、Pz 在視覺皮質附近。電極位置固定、不能移動，所以之後主要用 `--channels 4,5,7`。
- **訊號品質正常。** 濾波後每個 channel 約 5–7 µV。原始資料裡約 100,000 µV 的數值只是直流偏移，濾波會去掉。
- T7、T8、Fz 的 60 Hz 雜訊很強（接觸不好）；Fp1、Fp2 有大量眨眼和眼動訊號。
- 3 秒 window 的混淆矩陣中，誤判多半被判成 FORWARD（10 Hz）。

## 下一步
測試電腦螢幕是 165 Hz，可以直接用。只要左下角顯示 fps 約 165、dropped 接近 0 就沒問題。

錄製前：
- [ ] 距離螢幕 50–60 cm，關暗燈光
- [ ] 在 Cygnus 確認 O1、O2、Pz 的阻抗
- [ ] 記下 fps 和 dropped 數字
- [ ] 第 1–3 組由同一個人戴

三組錄製（每組約 5 分鐘，存全部 8 個 channel，方便之後離線比較 channel 組合）：
```powershell
# 1. 目前的頻率
python ssvep_test.py --stream Cygnus --fullscreen --rest --reps 10 --trial 5 --box 300 --channels 0,1,2,3,4,5,6,7
# 2. 避開 10 Hz
python ssvep_test.py --stream Cygnus --fullscreen --rest --reps 10 --trial 5 --box 300 --channels 0,1,2,3,4,5,6,7 --freqs 12,15,20
# 3. 較低頻的一組
python ssvep_test.py --stream Cygnus --fullscreen --rest --reps 10 --trial 5 --box 300 --channels 0,1,2,3,4,5,6,7 --freqs 8.57,12,15
```
（選做）第 4 組：換另一個人戴，用 1–3 中最好的那組頻率。

錄完要回傳：
- [ ] fps 和 dropped 數字
- [ ] 每組終端機 `====` 之間的結果
- [ ] `recordings\` 裡所有新的 `.npz` 檔
- [ ] 每個檔案是誰戴的、用哪組頻率

## 風險與待決定
- **決策門檻：** 2 秒 window 準確率 ≥ 80% 就繼續 SSVEP（EEG-only）；如果還是在 70% 左右，就改做 hybrid（眼動轉彎）。
- **只有 3 個 channel 在後腦**，SSVEP 可能一直偏弱。
- **比賽用的電腦**要和測試時用一樣的螢幕更新率和頻率設定。如果比賽換筆電，要先確認它的更新率。
- **比賽時要看螢幕**才能下指令，同時又要注意車子，準確率可能比測試時低。
- 程式還沒接車。接車時需要決定轉彎方式：偵測到就一直轉，或每次偵測固定轉一小段。
