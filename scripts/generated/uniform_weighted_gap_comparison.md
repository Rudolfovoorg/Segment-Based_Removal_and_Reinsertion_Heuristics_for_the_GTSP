# Uniform vs weighted raw-gap comparison

This report is parsed from the raw portions of the generated TeX figures. Lower gap is better. Percentages use only x-values present in both compared curves. Rows labelled `all insertion methods` pool all four fixed insertion methods. Average differences are in percentage points of gap: `U-W = mean(u_i - w_i)` and `W-U = mean(w_i - u_i)`.

## gap_w_time

| graph            | insertion method      | points | uniform better | weighted better | ties | avg U-W | avg W-U |
| ---------------- | --------------------- | -----: | -------------: | --------------: | ---: | ------: | ------: |
| GTSP             | single no reinsert    |     51 |        84.314% |         15.686% |   0% |  -0.011 |   0.011 |
| GTSP             | single reinsert       |     41 |        80.488% |         19.512% |   0% |   0.009 |  -0.009 |
| GTSP             | all reinsert          |     31 |        77.419% |         22.581% |   0% |   0.099 |  -0.099 |
| GTSP             | all no reinsert       |     41 |           100% |              0% |   0% |  -0.371 |   0.371 |
| GTSP             | all insertion methods |    164 |        85.976% |         14.024% |   0% |  -0.075 |   0.075 |
| MOM              | single no reinsert    |     51 |        62.745% |         37.255% |   0% |  -0.027 |   0.027 |
| MOM              | single reinsert       |     41 |             0% |            100% |   0% |   0.113 |  -0.113 |
| MOM              | all reinsert          |     31 |           100% |              0% |   0% |  -0.079 |   0.079 |
| MOM              | all no reinsert       |     41 |           100% |              0% |   0% |  -0.240 |   0.240 |
| MOM              | all insertion methods |    164 |        63.415% |         36.585% |   0% |  -0.055 |   0.055 |
| BAF              | single no reinsert    |     51 |        31.373% |         68.627% |   0% |   0.156 |  -0.156 |
| BAF              | single reinsert       |     41 |             0% |            100% |   0% |   1.035 |  -1.035 |
| BAF              | all reinsert          |     31 |        64.516% |         35.484% |   0% |  -0.221 |   0.221 |
| BAF              | all no reinsert       |     41 |        46.341% |         53.659% |   0% |  -0.033 |   0.033 |
| BAF              | all insertion methods |    164 |        33.537% |         66.463% |   0% |   0.257 |  -0.257 |
| GTSP + MOM + BAF | single no reinsert    |     51 |        33.333% |         66.667% |   0% |   0.039 |  -0.039 |
| GTSP + MOM + BAF | single reinsert       |     41 |             0% |            100% |   0% |   0.385 |  -0.385 |
| GTSP + MOM + BAF | all reinsert          |     31 |        77.419% |         22.581% |   0% |  -0.067 |   0.067 |
| GTSP + MOM + BAF | all no reinsert       |     41 |        97.561% |          2.439% |   0% |  -0.215 |   0.215 |
| GTSP + MOM + BAF | all insertion methods |    164 |        49.390% |         50.610% |   0% |   0.042 |  -0.042 |

## gap_w_cluster_size

| graph            | insertion method      | points | uniform better | weighted better | ties    | avg U-W | avg W-U |
| ---------------- | --------------------- | -----: | -------------: | --------------: | ------: | ------: | ------: |
| GTSP             | single no reinsert    |     56 |        37.500% |         21.429% | 41.071% |  -0.031 |   0.031 |
| GTSP             | single reinsert       |     56 |        17.857% |          8.929% | 73.214% |  -0.013 |   0.013 |
| GTSP             | all reinsert          |     56 |            25% |          8.929% | 66.071% |  -0.043 |   0.043 |
| GTSP             | all no reinsert       |     56 |        39.286% |          1.786% | 58.929% |  -0.113 |   0.113 |
| GTSP             | all insertion methods |    224 |        29.911% |         10.268% | 59.821% |  -0.050 |   0.050 |
| MOM              | single no reinsert    |      8 |            50% |         37.500% | 12.500% |  -0.014 |   0.014 |
| MOM              | single reinsert       |      8 |        37.500% |         37.500% |     25% |   0.003 |  -0.003 |
| MOM              | all reinsert          |      8 |            50% |         12.500% | 37.500% |  -0.084 |   0.084 |
| MOM              | all no reinsert       |      8 |        62.500% |             25% | 12.500% |  -0.116 |   0.116 |
| MOM              | all insertion methods |     32 |            50% |         28.125% | 21.875% |  -0.053 |   0.053 |
| BAF              | single no reinsert    |     41 |        51.220% |         46.341% |  2.439% |   0.906 |  -0.906 |
| BAF              | single reinsert       |     41 |        24.390% |         48.780% | 26.829% |   0.576 |  -0.576 |
| BAF              | all reinsert          |     41 |        24.390% |         19.512% | 56.098% |  -0.019 |   0.019 |
| BAF              | all no reinsert       |     41 |        17.073% |         12.195% | 70.732% |  -0.050 |   0.050 |
| BAF              | all insertion methods |    164 |        29.268% |         31.707% | 39.024% |   0.353 |  -0.353 |
| GTSP + MOM + BAF | single no reinsert    |     61 |        44.262% |         39.344% | 16.393% |   0.295 |  -0.295 |
| GTSP + MOM + BAF | single reinsert       |     61 |        22.951% |         39.344% | 37.705% |   0.185 |  -0.185 |
| GTSP + MOM + BAF | all reinsert          |     61 |        32.787% |         14.754% | 52.459% |  -0.034 |   0.034 |
| GTSP + MOM + BAF | all no reinsert       |     61 |        44.262% |          6.557% | 49.180% |  -0.091 |   0.091 |
| GTSP + MOM + BAF | all insertion methods |    244 |        36.066% |             25% | 38.934% |   0.089 |  -0.089 |

