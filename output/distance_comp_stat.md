## Distance compsarison
### One-sample t-test
one-sample t-test to test if the distance ratio is smaller than 1

Solo, _R. speratus_: _t_<sub>39</sub> = -10.32, _P_ = 0.000; normality P = 0.021

Tandem, _R. speratus_: _t_<sub>36</sub> = -8.33, _P_ = 0.000; normality P = 0.002

Solo, _C. formosanus_: _t_<sub>19</sub> = -22.35, _P_ = 0.000; normality P = 0.991

Tandem, _C. formosanus_: _t_<sub>33</sub> = -7.22, _P_ = 0.000; normality P = 0.134

### LMM type II ANOVA comp between species / type

dis_ratio ~ species * type + (1 | study) 

LMM, species: χ<sup>2</sup><sub>1</sub> = 2.948, _P_ = 0.086;

LMM, type: χ<sup>2</sup><sub>1</sub> = 102.679, _P_ = 0.000;

LMM, interaction: χ<sup>2</sup><sub>1</sub> = 2.789, _P_ = 0.095;

### LMM type II ANOVA comp between species / type

dis_ratio ~ species * sex 

LM, species: χ<sup>2</sup><sub>1</sub> = 3.202, _P_ = 0.079;

LM, type: χ<sup>2</sup><sub>1</sub> = 3.076, _P_ = 0.085;

LM, interaction: χ<sup>2</sup><sub>1</sub> = 0.001, _P_ = 0.976;

## Between head and tail within leader and follower
## Distance comparison
### One-sample t-test
one-sample t-test to test if the distance ratio is smaller than 1

Follower, _C. formosanus_: _t_<sub>9</sub> = -8.79, _P_ = 0.000

Leader, _C. formosanus_: _t_<sub>9</sub> = -8.86, _P_ = 0.000

Follower, _R. speratus_: _t_<sub>19</sub> = -6.09, _P_ = 0.000

Leader, _R. speratus_: _t_<sub>19</sub> = -6.50, _P_ = 0.000

### LMM type II ANOVA comp between species / type

dis_ratio ~ species * role 

LM, species: χ<sup>2</sup><sub>1</sub> = 5.912, _P_ = 0.018;

LM, type: χ<sup>2</sup><sub>1</sub> = 7.649, _P_ = 0.008;

LM, interaction: χ<sup>2</sup><sub>1</sub> = 5.218, _P_ = 0.026;

