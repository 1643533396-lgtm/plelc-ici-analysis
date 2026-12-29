# Input contract

UTF-8 CSV, one header, numeric fields, blank cells for missing values. Flags use 0 for no and 1 for yes unless specified. No identifiers, free text or exact calendar dates. Row order has no role in subject linkage. All files must be prepared and retained within an approved private environment. The analysis starts after clinical adjudication.

## study.csv

One row per eligible participant. The following is a header, not a data record.

~~~
age,smoke,ecog,T,N,center,year,induction_chemo,induction,ever,dna0,dna1,dna2,fav1,fav,delay,time,event,death,dose,fractions,concurrent,pneumonitis,esophagitis,hematologic,fatal,interruption,stage,path,male,os,adj,gap,scan,technique,progression
~~~

| Fields | Definition |
| --- | --- |
| age, male, smoke, ecog | Age in years, male indicator, smoking history indicator, numeric ECOG performance status. |
| T, N, stage | Numeric clinical T and N categories. AJCC 8 stage II = 0, IIIA = 1, IIIB = 2, IIIC = 3. |
| center, year | Integer center code and initial treatment year. |
| path | 0 definitive chemoradiotherapy, 1 surgery alone, 2 surgery followed by radiotherapy with or without chemotherapy. |
| induction_chemo, induction, adj | Induction chemotherapy, induction ICI, adjuvant chemotherapy. The last is descriptive only. |
| dna0, dna1, dna2 | Plasma EBV DNA copies/mL at baseline, after induction and after local treatment. dna0 and dna1 may be blank. Post-treatment dna2 is required. Positive at 200 or more. |
| fav1, fav | Favorable treatment response at t1 (optional) and t2 (required). Use the adjudicated pathway-specific classification. Do not infer surgical margins from imaging. |
| gap, scan | Absolute gap between t2 tests (days, at most 30) and days from local completion to t2 imaging. |
| ever, delay | Eligible consolidation ICI initiated after paired assessments, within 180 days of local completion and before progression. delay is days from the later assessment to first dose. Blank if never exposed, including when the source uses a zero placeholder. Zero only for same-day initiation. |
| time, event, progression | Days from t2 to first progression, death or censoring. event includes progression or death. progression excludes deaths without known progression. |
| os, death | Days from t2 to death or censoring and death flag. If OS is stored from treatment initiation, subtract the treatment-to-t2 interval. |
| dose, fractions, concurrent, technique | Total Gy, number of fractions, concurrent chemotherapy flag and technique (1 IMRT, 2 VMAT, 3 SBRT, 4 3D-CRT). Use numeric values without units, blank when not applicable. |
| pneumonitis, esophagitis, hematologic, fatal, interruption | RT grade ≥3 pneumonitis, esophagitis, hematologic toxicity, treatment-related death and RT interruption indicators. Separate from immune attribution. |

Censor endpoints at the locked cutoff before preparing input. Exclude records ineligible for the original analysis before creating this file. The code cannot verify clinical eligibility, duplicates, attribution or calendar cutoffs from numeric summaries alone.

## courses.csv

One row per eligible consolidation recipient, independent of study.csv ordering. Fields:

* agent: 0 unknown or ambiguous, 1 tislelizumab, 2 sintilimab, 3 pembrolizumab, 4 durvalumab, 5 camrelizumab, 6 toripalimab, 7 atezolizumab, 8 nivolumab, 9 sugemalimab, 10 penpulimab.
* stop: 0 unknown or unresolved status, 1 ongoing, 2 ended because of adverse events, 3 patient preference, 4 completed the individually documented intended duration or cycle count, 5 progression, 6 ended but reason unclear, 7 death, 8 documented temporary interruption for an adverse event. Report 2–7 as ended, 2–8 as ended or interrupted, and 2 plus 8 for adverse events including interruptions. Do not infer permanent cessation from a hold.
* days: raw nonnegative integer date difference (last recorded consolidation dose minus first consolidation dose). A single dose has input 0. The script adds one exactly once to obtain inclusive calendar duration. Leave missing dates blank. Include ongoing courses with both dates, excluding doses after progression or the locked cutoff. Do not impute dates from cycle schedules.
* irae: 0 unassessable, 1 explicitly negative, 2 documented event without confirmed grade ≥3, 3 confirmed grade ≥3.
* dermatitis, thyroid, hepatitis, lung, colitis: binary indicators of documented immune-related dermatitis, hypothyroidism, hepatitis, pneumonitis and colitis. Use the five matching severe_ prefixed fields for grade ≥3 of each specific type. Do not propagate a patient's maximum grade to other types. Flags may overlap.
 
## post.csv

One row per documented progression. Exclude death without previous progression. Fields: status (0 unavailable or unresolved, 1 confirmed no subsequent treatment, 2 subsequent treatment documented), chemotherapy, immunotherapy, radiotherapy, surgery. Each modality is 1 if recorded after progression by cutoff and 0 otherwise. Modalities can overlap. Planned treatment alone does not count. For unknown status, zero modality flags do not prove absence of treatment.
