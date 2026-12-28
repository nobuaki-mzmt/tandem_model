### Group Ret_spe | tandem

mean_p_to_a_angle_change_deg ~ state + (1 | name) 

LMM, group Ret_spe | tandem: χ<sup>2</sup><sub>3</sub> = 331.168, _P_ = 0.000;

### Tukey pairwise comparison


	 Simultaneous Tests for General Linear Hypotheses

Multiple Comparisons of Means: Tukey Contrasts


Fit: lmer(formula = mean_p_to_a_angle_change_deg ~ state + (1 | name), 
    data = df_sub)

Linear Hypotheses:
              Estimate Std. Error z value Pr(>|z|)    
TF - FF == 0  0.005207   0.012264   0.425    0.974    
FT - FF == 0  0.143092   0.012264  11.668   <1e-06 ***
TT - FF == 0 -0.075647   0.012264  -6.168   <1e-06 ***
FT - TF == 0  0.137885   0.012264  11.243   <1e-06 ***
TT - TF == 0 -0.080854   0.012264  -6.593   <1e-06 ***
TT - FT == 0 -0.218740   0.012264 -17.836   <1e-06 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
(Adjusted p values reported -- single-step method)

### Group Cop_for | tandem

mean_p_to_a_angle_change_deg ~ state + (1 | name) 

LMM, group Cop_for | tandem: χ<sup>2</sup><sub>3</sub> = 450.329, _P_ = 0.000;

### Tukey pairwise comparison


	 Simultaneous Tests for General Linear Hypotheses

Multiple Comparisons of Means: Tukey Contrasts


Fit: lmer(formula = mean_p_to_a_angle_change_deg ~ state + (1 | name), 
    data = df_sub)

Linear Hypotheses:
             Estimate Std. Error z value Pr(>|z|)    
TF - FF == 0  0.04190    0.01082   3.872   <0.001 ***
FT - FF == 0  0.13646    0.01082  12.611   <0.001 ***
TT - FF == 0 -0.08928    0.01082  -8.251   <0.001 ***
FT - TF == 0  0.09456    0.01082   8.738   <0.001 ***
TT - TF == 0 -0.13119    0.01082 -12.123   <0.001 ***
TT - FT == 0 -0.22575    0.01082 -20.862   <0.001 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
(Adjusted p values reported -- single-step method)

### Group Cop_for | solo

mean_p_to_a_angle_change_deg ~ state + (1 | name) 

LMM, group Cop_for | solo: χ<sup>2</sup><sub>3</sub> = 646.114, _P_ = 0.000;

### Tukey pairwise comparison


	 Simultaneous Tests for General Linear Hypotheses

Multiple Comparisons of Means: Tukey Contrasts


Fit: lmer(formula = mean_p_to_a_angle_change_deg ~ state + (1 | name), 
    data = df_sub)

Linear Hypotheses:
             Estimate Std. Error z value Pr(>|z|)    
TF - FF == 0 -0.05664    0.01511  -3.749  0.00121 ** 
FT - FF == 0  0.21639    0.01511  14.323  < 0.001 ***
TT - FF == 0 -0.15400    0.01511 -10.193  < 0.001 ***
FT - TF == 0  0.27303    0.01511  18.072  < 0.001 ***
TT - TF == 0 -0.09735    0.01511  -6.444  < 0.001 ***
TT - FT == 0 -0.37039    0.01511 -24.516  < 0.001 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
(Adjusted p values reported -- single-step method)

### Group Ret_spe | solo

mean_p_to_a_angle_change_deg ~ state + (1 | name) 

LMM, group Ret_spe | solo: χ<sup>2</sup><sub>3</sub> = 1048.905, _P_ = 0.000;

### Tukey pairwise comparison


	 Simultaneous Tests for General Linear Hypotheses

Multiple Comparisons of Means: Tukey Contrasts


Fit: lmer(formula = mean_p_to_a_angle_change_deg ~ state + (1 | name), 
    data = df_sub)

Linear Hypotheses:
              Estimate Std. Error z value Pr(>|z|)    
TF - FF == 0 -0.050185   0.009729  -5.158 1.13e-06 ***
FT - FF == 0  0.158963   0.009729  16.338  < 1e-06 ***
TT - FF == 0 -0.149218   0.009729 -15.337  < 1e-06 ***
FT - TF == 0  0.209149   0.009729  21.497  < 1e-06 ***
TT - TF == 0 -0.099033   0.009729 -10.179  < 1e-06 ***
TT - FT == 0 -0.308181   0.009729 -31.675  < 1e-06 ***
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
(Adjusted p values reported -- single-step method)

