# Uniform vs weighted gap comparison

This report is parsed from the generated TeX figures. Lower gap is better. Percentages use only x-values present in both compared curves. Rows labelled `all insertion methods` pool all four fixed insertion methods. Average differences are in percentage points of gap: `U-W = mean(u_i - w_i)` and `W-U = mean(w_i - u_i)`.

## gap_w_time

| graph            | insertion method      | points | uniform better | weighted better | ties | avg U-W | avg W-U |
| ---------------- | --------------------- | -----: | -------------: | --------------: | ---: | ------: | ------: |
| GTSP             | single no reinsert    |     51 |        90.196% |          9.804% |   0% |  -0.070 |   0.070 |
| GTSP             | single reinsert       |     41 |        90.244% |          9.756% |   0% |  -0.021 |   0.021 |
| GTSP             | all reinsert          |     31 |        77.419% |         22.581% |   0% |  -0.061 |   0.061 |
| GTSP             | all no reinsert       |     41 |           100% |              0% |   0% |  -0.555 |   0.555 |
| GTSP             | all insertion methods |    164 |        90.244% |          9.756% |   0% |  -0.177 |   0.177 |
| MOM              | single no reinsert    |     51 |        66.667% |         33.333% |   0% |  -0.013 |   0.013 |
| MOM              | single reinsert       |     41 |         4.878% |         95.122% |   0% |   0.121 |  -0.121 |
| MOM              | all reinsert          |     31 |           100% |              0% |   0% |  -0.115 |   0.115 |
| MOM              | all no reinsert       |     41 |           100% |              0% |   0% |  -0.187 |   0.187 |
| MOM              | all insertion methods |    164 |        65.854% |         34.146% |   0% |  -0.042 |   0.042 |
| BAF              | single no reinsert    |     51 |        19.608% |         80.392% |   0% |   0.279 |  -0.279 |
| BAF              | single reinsert       |     41 |             0% |            100% |   0% |   1.036 |  -1.036 |
| BAF              | all reinsert          |     31 |        64.516% |         35.484% |   0% |  -0.148 |   0.148 |
| BAF              | all no reinsert       |     41 |        53.659% |         46.341% |   0% |   0.049 |  -0.049 |
| BAF              | all insertion methods |    164 |        31.707% |         68.293% |   0% |   0.330 |  -0.330 |
| GTSP + MOM + BAF | single no reinsert    |     51 |        41.176% |         58.824% |   0% |   0.041 |  -0.041 |
| GTSP + MOM + BAF | single reinsert       |     41 |             0% |            100% |   0% |   0.382 |  -0.382 |
| GTSP + MOM + BAF | all reinsert          |     31 |        87.097% |         12.903% |   0% |  -0.125 |   0.125 |
| GTSP + MOM + BAF | all no reinsert       |     41 |           100% |              0% |   0% |  -0.268 |   0.268 |
| GTSP + MOM + BAF | all insertion methods |    164 |        54.268% |         45.732% |   0% |   0.018 |  -0.018 |

## gap_w_cluster_size

| graph            | insertion method      | points | uniform better | weighted better | ties    | avg U-W | avg W-U |
| ---------------- | --------------------- | -----: | -------------: | --------------: | ------: | ------: | ------: |
| GTSP             | single no reinsert    |     56 |        60.714% |         26.786% | 12.500% |  -0.032 |   0.032 |
| GTSP             | single reinsert       |     56 |        37.500% |          3.571% | 58.929% |  -0.014 |   0.014 |
| GTSP             | all reinsert          |     56 |        42.857% |         12.500% | 44.643% |  -0.045 |   0.045 |
| GTSP             | all no reinsert       |     56 |        82.143% |              0% | 17.857% |  -0.113 |   0.113 |
| GTSP             | all insertion methods |    224 |        55.804% |         10.714% | 33.482% |  -0.051 |   0.051 |
| MOM              | single no reinsert    |     28 |        46.429% |         53.571% |      0% |  -0.001 |   0.001 |
| MOM              | single reinsert       |     28 |        17.857% |         46.429% | 35.714% |   0.008 |  -0.008 |
| MOM              | all reinsert          |     28 |        78.571% |          7.143% | 14.286% |  -0.028 |   0.028 |
| MOM              | all no reinsert       |     28 |        82.143% |              0% | 17.857% |  -0.048 |   0.048 |
| MOM              | all insertion methods |    112 |        56.250% |         26.786% | 16.964% |  -0.017 |   0.017 |
| BAF              | single no reinsert    |     41 |        31.707% |         68.293% |      0% |   0.966 |  -0.966 |
| BAF              | single reinsert       |     41 |        19.512% |         75.610% |  4.878% |   0.574 |  -0.574 |
| BAF              | all reinsert          |     41 |        65.854% |         26.829% |  7.317% |  -0.015 |   0.015 |
| BAF              | all no reinsert       |     41 |        60.976% |         12.195% | 26.829% |  -0.051 |   0.051 |
| BAF              | all insertion methods |    164 |        44.512% |         45.732% |  9.756% |   0.369 |  -0.369 |
| GTSP + MOM + BAF | single no reinsert    |     66 |        39.394% |         60.606% |      0% |   0.241 |  -0.241 |
| GTSP + MOM + BAF | single reinsert       |     66 |        27.273% |         54.545% | 18.182% |   0.144 |  -0.144 |
| GTSP + MOM + BAF | all reinsert          |     66 |        84.848% |          4.545% | 10.606% |  -0.031 |   0.031 |
| GTSP + MOM + BAF | all no reinsert       |     66 |        92.424% |              0% |  7.576% |  -0.087 |   0.087 |
| GTSP + MOM + BAF | all insertion methods |    264 |        60.985% |         29.924% |  9.091% |   0.067 |  -0.067 |

