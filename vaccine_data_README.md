# Vaccine Adverse Events Data

`vaccine_adverse_events.csv` contains the frequency table of systemic
adverse events used in the "Vaccine adverse events" application
(Section 6.1) of:

Oladoja, R. O. Zero-Inflated Complex Tri-Parametric Pearson
Distribution for Count Data: Methodology, Applications, and an R
Package Implementation.

## Description

The data record the number of systemic adverse events observed after
each of four injections given to 1,005 study participants, giving
4,020 injection-occasions (not independent participants). The table
below reports, for each observed count `y`, the number of
injection-occasions with exactly that many adverse events.

| Column | Description |
|---|---|
| `adverse_events` | Number of adverse events observed (y = 0, 1, 2, ...) |
| `frequency` | Number of injection-occasions with that count |

n = 4,020; mean = 1.507; variance = 2.903; dispersion index = 1.927;
35.75% of injection-occasions report zero adverse events.

## Provenance

This is a secondary, retrospective, aggregate/de-identified summary
originally reported in the author's Master's thesis:

Oladoja, R. O. (2021). *Complex Tri-Parametric Pearson Distribution
and Its Applications*. Master's thesis, Kwara State University,
Malete, Nigeria.

The data were collected under the ethical review and informed consent
procedures applicable at the time and institution of original data
collection. Only aggregated, non-identifiable injection-occasion
counts are provided here; no participant-level or identifying
information is included.

## Expanding to individual-level counts

The frequency table above can be expanded to a vector of 4,020
individual injection-occasion counts (e.g., for direct use with
fitting functions expecting a raw data vector) as follows:

```r
df <- read.csv("vaccine_adverse_events.csv")
y <- rep(df$adverse_events, df$frequency)
length(y)   # 4020
mean(y)     # 1.507
```
