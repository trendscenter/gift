Here are the steps for Filterbank beta (v4.0.6.51):
1) Download & install latest GIFT with Filterbank Beta
2) goto dir close to a previous run (perhaps with neuromark), making it easy to find that param file
3) start gift
4) Click [Dynamic Functional Connectivity] button
5) Click [Temporal dFNC (ICA)] button
6) Click [Setup...]
7) When asked for "Select ICA/dFNC param file", goto your previous run and select that parameter file (mentioned at step2)
8) Select output dir
9) dFNC Setup Analysis window pops up and here you in the menu click[dFNC-Defaults]
10) In the left pane click [Dynamic FNC]
11) In the right pane select dFNC method [Filterbank]
12) Choose your Filterbank settings and then click [OK]
13) Back at FNC Setup Analysis window, click [+] to add components
14) Click [Run]
15) Back to dfnc_toolbox window, click [Post-processing]
16) Select your *dfnc.mat file
17) Filterbank Postprocessing Window appears, where you may select your settings and then click [Done]
18) Back to dfnc_toolbox window, click [Display]
19) Display dFNC window only supports [Cluster stats] at this time, and hten click [Display]
20) Report only supports the FNCs and state vector stats (attached)
21) Back to dfnc_toolbox window, click [Stats]
22) At dFNC Stats GUI, click [Two sample t-test]
23) Efter name of group 1 and select subjects and click [ok]
24) Efter name of group 2 and select subjects and click [ok]
25) Click [Calculate] and FB report should display
