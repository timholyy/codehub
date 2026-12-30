#' @TODO 临床信息简单处理
#' @title ### 临床信息简单处理
#' @param input_clin 输入的临床信息
#' @param samplecol 样本id列名，NULL则不处理
#' @param timecol 生存时间列，NULL则不处理
#' @param statuscol 生存状态列，NULL则不处理
#' @param timetype 生存时间类型简写，用于标准化列名，需与time类型保持一致；比如OS，则结果中会生成OS.time和OS两列，与TCGA格式对应
#' @param timescale 转换成days的时间变化，1、30、365，默认为1
#' @param stagecol 分期列，NULL则不处理
#' @param agecol 年龄列，NULL则不处理
#' @param gendercol 性别列，NULL则不处理；默认1是Female，0是Male
#' @param gradecol 分级列，NULL则不处理
#' @param smokingcol 吸烟列，NULL则不处理
#' @param alcoholcol 喝酒列，NULL则不处理
#' @param responsecol 免疫治疗/化疗反应列，NULL则不处理
#' @param Responsecol 免疫治疗/化疗反应分组列，NULL则不处理
#' @return *vector*
#' @examples
#' @author *CY*
clinical_pro_v2 <- function(input_clin = NULL, samplecol = NULL, timecol = NULL, statuscol = NULL, timetype = NULL, stagecol = NULL, agecol = NULL,
                            gendercol = NULL, gradecol = NULL, responsecol = NULL, Responsecol = NULL, timescale = 1,
                            smokingcol = NULL, alcoholcol = NULL) {
    library(tidyverse)
    clin <- input_clin
    if (!is.null(samplecol)) {
        clin[, "sample"] <- clin[, samplecol]
    }
    if (!is.null(stagecol)) {
        clin[, "Stage"] <- clin[, stagecol]
        clin <- clin %>%
            mutate(Stage.Details = case_when(
                Stage %in% c(
                    "Stage I", "Stage IA", "Stage IB", "Stage IC",
                    "I", "IA", "IB", "IC", "Stage 1", "1",
                    "iA", "iB", "iC", "Ia", "Ib", "Ic",
                    "stage i", "stage ia", "stage ib", "stage ic",
                    "i", "ia", "ib", "ic", "stage 1", "Ⅰ",
                    "STAGE 1", "STAGE1", "1A", "1B", "1AE",
                    "1a", "1b", "T1b", "T1a", "IB1", "IB2"
                ) ~ "I",
                Stage %in% c(
                    "Stage II", "Stage IIA", "Stage IIB", "Stage IIC",
                    "II", "IIA", "IIB", "IIC", "Stage 2", "2",
                    "iiA", "iiB", "iiC", "IIa", "IIb", "IIc",
                    "stage ii", "stage iia", "stage iib", "stage iic",
                    "ii", "iia", "iib", "iic", "stage 2", "Ⅱ",
                    "STAGE 2", "STAGE2", "2A", "2AE", "2B", "2BE",
                    "2a", "2b", "T2a", "T2b"
                ) ~ "II",
                Stage %in% c(
                    "Stage III", "Stage IIIA", "Stage IIIB", "Stage IIIC",
                    "III", "IIIA", "IIIB", "IIIC", "3b", "3a",
                    "iiiA", "iiiB", "iiiC", "IIIa", "IIIb", "IIIc",
                    "Stage 3", "Stage 4", "3", "4", "III/IV", "stage iii", "stage iiia", "stage iiib", "stage iiic",
                    "iii", "iiia", "iiib", "iiic",
                    "stage 3", "3", "Ⅲ",
                    "STAGE 3", "STAGE3",
                    "3A", "3AE", "3B", "3BE", "T3"
                ) ~ "III",
                Stage %in% c(
                    "Stage IV", "Stage IVA", "Stage IVB", "Stage IVC",
                    "IV", "IVA", "IVB", "IVC",
                    "ivA", "ivB", "ivC", "IVa", "IVb", "IVc",
                    "Stage 4", "4",
                    "stage iv", "stage iva", "stage ivb", "stage ivc", "iv", "iva", "ivb", "ivc",
                    "stage 4", "4",
                    "STAGE 4", "STAGE4",
                    "4A", "4B"
                ) ~ "IV"
            )) %>%
            mutate(Stage = factor(case_when(
                Stage %in% c(
                    "Stage I", "Stage IA", "Stage IB", "Stage IC", "Stage II", "Stage IIA", "Stage IIB", "Stage IIC",
                    "I", "IA", "IB", "IC", "II", "IIA", "IIB", "IIC", "Stage 1", "Stage 2", "1", "2", "I/II",
                    "iA", "iB", "iC", "iiA", "iiB", "iiC", "Ia", "Ib", "Ic", "IIa", "IIb", "IIc",
                    "stage i", "stage ia", "stage ib", "stage ic", "stage ii", "stage iia", "stage iib", "stage iic",
                    "i", "ia", "ib", "ic", "ii", "iia", "iib", "iic", "stage 1", "stage 2", "i/ii", "Ⅰ", "Ⅱ",
                    "STAGE 1", "STAGE 2", "STAGE1", "STAGE2", "1A", "1B", "1AE", "2A", "2AE", "2B", "2BE",
                    "1a", "2a", "1b", "2b", "T1b", "T1a", "T2a", "T2b", "IB1", "IB2"
                    # ## 尿路上皮癌的TNM
                    # , "T1", "T2", "Ta"
                    # "TaN0M0","TisN0M0","T1N0M0","T1bN0M0","T2N0M0","T2aN0M0","T2bN0M0","cT1","cT1N0","cT1N0M0","cTa","cTa-T1N0",
                    # "cTa/isN0M0","cTaN0","cTaN0M0","cTisN0M0","cT2N0M0","cTis/cT2N0M0"
                ) ~ "I/II",
                Stage %in% c(
                    "Stage III", "Stage IIIA", "Stage IIIB", "Stage IIIC", "Stage IV", "Stage IVA", "Stage IVB", "Stage IVC",
                    "III", "IIIA", "IIIB", "IIIC", "IV", "IVA", "IVB", "IVC", "3b", "3a",
                    "iiiA", "iiiB", "iiiC", "ivA", "ivB", "ivC", "IIIa", "IIIb", "IIIc", "IVa", "IVb", "IVc",
                    "Stage 3", "Stage 4", "3", "4", "III/IV", "stage iii", "stage iiia", "stage iiib", "stage iiic",
                    "stage iv", "stage iva", "stage ivb", "stage ivc", "iii", "iiia", "iiib", "iiic", "iv", "iva", "ivb", "ivc",
                    "stage 3", "stage 4", "3", "4", "iii/iv", "Ⅲ",
                    "STAGE 3", "STAGE 4", "STAGE3", "STAGE4",
                    "3A", "3AE", "3B", "3BE", "4A", "4B", "T3"
                    # ## 尿路上皮癌的TNM
                    # ,"T3", "T4"
                    # "T4N0M0","T3bN2M0","T3N0M0","T4N1M0","T3NxM0","T4N2M0","T4AN0M0","T4NxM0","T3aN0M0","T3bN0M0","T4aN0M0",
                    # "T2N1M0","T3N1M0","T4aN1M0","T2N2M0","TaN3M1","T2N0M1","T2N1M1","T3aN2M1","T4N0M1","T4N1M1","T4N2M1",
                    # "cT3aN0M0","cT3bN0M0","cT4aN0M0","cT4bN0M0","pT3bN0M0","cT2N+M+","cT2N+M0","cT2N0M+","cT3bN+M+","cT3bN+M0",
                    # "cT3bN0M+","cT4aN+M+","cT4bN0M+","CT1N+M+"
                ) ~ "III/IV"
            ),
            levels = c("I/II", "III/IV")
            ))
    }
    if (!is.null(smokingcol)) {
        clin[, "Smoking"] <- clin[, smokingcol]
        clin <- clin %>% mutate(Smoking = factor(case_when(
            Smoking %in% c(
                "1", "YES", "yes", "Yes", "Ever", "Smoker", "Former", "Current", "Ex-smoker", "ever",
                "CURRENT", "PREVIOUS", "Smoked in the past", "Currently smoking", "Y", "current", "ex", "current smoker",
                "smoker"
            ) ~ "Yes",
            Smoking %in% c("0", "NO", "no", "No", "Never", "NeverSmoker", "NEVER", "Never smoked", "never", "N", "never smoker") ~ "No"
        ),
        levels = c("No", "Yes")
        ))
    }
    if (!is.null(alcoholcol)) {
        clin[, "Alcohol"] <- clin[, alcoholcol]
        clin <- clin %>% mutate(Alcohol = factor(case_when(
            Alcohol %in% c("1", "YES", "yes", "Yes", "CURRENT", "PREVIOUS") ~ "Yes",
            Alcohol %in% c("0", "NO", "no", "No", "NEVER") ~ "No"
        ),
        levels = c("No", "Yes")
        ))
    }
    if (!is.null(gradecol)) {
        clin[, "Grade"] <- clin[, gradecol]
        clin <- clin %>% mutate(
            Grade.Details = case_when(
            Grade %in% c(
                "1", "g1", "G1", "Grade1", "grade1", "I"
            ) ~ "G1",
            Grade %in% c(
                "2", "g2", "G2", "Grade2", "grade2","II"
            ) ~ "G2",
            Grade %in% c(
                "3", "g3", "G3", "Grade3","III"
            ) ~ "G3",
            Grade %in% c(
                "grade4", "4", "g4", "G4", "Grade4", "grade4", "IV"
            ) ~ "G4"
        )) %>% 
            mutate(Grade = factor(case_when(
            Grade %in% c(
                "1", "g1", "G1", "Grade1", "grade1", "2", "g2", "G2", "Grade2", "grade2", "Low", "low",
                "Moderate Differentiation", "WELL DIFFERENTIATED", "I", "II", "mod"
            ) ~ "G1/2",
            Grade %in% c(
                "3", "g3", "G3", "Grade3", "grade4", "4", "g4", "G4", "Grade4", "grade4", "High", "high",
                "POORLY DIFFERENTIATED", "III", "IV", "poor"
            ) ~ "G3/4"
        ),
        levels = c("G1/2", "G3/4")
        ))
    }
    if (!is.null(agecol)) {
        clin[, "Age"] <- clin[, agecol]
        clin <- clin %>% mutate(Age = factor(case_when(
            Age < 60 ~ "Age<60",
            Age >= 60 ~ "Age>=60"
        ),
        levels = c("Age<60", "Age>=60")
        ))
    }
    if (!is.null(gendercol)) {
        clin[, "Gender"] <- clin[, gendercol]
        clin <- clin %>% mutate(Gender = factor(case_when(
            Gender %in% c("Female", "female", "F", "FEMALE", "1", "f") ~ "Female",
            Gender %in% c("Male", "male", "M", "MALE", "0", "m") ~ "Male"
        ), levels = c("Female", "Male")))
    }
    if (!is.null(timecol)) {
        time <- str_glue("{timetype}.time")
        clin[, time] <- clin[, timecol]
        clin[, time] <- as.numeric(clin[, time]) * timescale
        # clin <- clin %>% mutate({get0(time)} = as.numeric({get0(time)}) * timescale)
    }
    if (!is.null(statuscol)) {
        status <- timetype
        clin[, status] <- clin[, statuscol]
        clin[, status] <- case_when(
            clin[, status] %in% c(
                "Alive", "alive", "0", "no death", "NED", "AWD", "AUN", "FALSE", "alive or censored, 1: dead) : 0",
                "NO", "no", "No", "ALIVE", "A", "ANED", "AWD1", "survival", "uncensored", "N", "no recurrence"
            ) ~ 0,
            clin[, status] %in% c(
                "Dead", "dead", "death", "1", "DOD", "DOC", "DUN", "TRUE", "Dead -unk cause", "Dead-non OC",
                "Dead-oral ca", "D", "censored", "Death", "Death*", "death due to metas", "death due to other cause",
                "alive or censored, 1: dead) : 1", "deceased", "YES", "yes", "Yes", "DEAD", "Y", "Deceased", "recurrence"
            ) ~ 1
        ) %>% as.numeric()
    }
    if (!is.null(Responsecol)) {
        clin[, "Response"] <- clin[, Responsecol]
        clin <- clin %>% mutate(Response = case_when(
            Response %in% c(
                "CR", "cr", "Complete Response", "complete response", "CompleteResponse", "completeresponse",
                "PR", "pr", "Partial Response", "partial response", "PartialResponse", "partialresponse",
                "CR/PR", "cr/pr", "CompleteResponse/PartialResponse", "completeresponse/partialresponse", "CRPR", "crpr",
                "PR/CR", "pr/cr", "PartialResponse/CompleteResponse", "partialresponse/completeresponse", "PRCR", "prcr",
                "Yes", "Y", "yes", "YES", "responder", "Hematological Improvement"
            ) ~ "R",
            Response %in% c(
                "PD", "pd", "Progressive Disease", "progressive sisease", "ProgressiveDisease", "progressivesisease",
                "SD", "sd", "Stable Disease", "stable disease", "StableDisease", "stabledisease",
                "SD/PD", "sd/pd", "ProgressiveDisease/StableDisease", "progressivedisease/stabledisease", "SDPD", "sdpd",
                "PD/SD", "pd/sd", "StableDisease/ProgressiveDisease", "stabledisease/progressivedisease", "PDSD", "pdsd",
                "No", "N", "no", "NO", "non-responder"
            ) ~ "NoR"
        ))
    }
    if (!is.null(responsecol)) {
        clin[, "response"] <- clin[, responsecol]
        clin <- clin %>% mutate(response = case_when(
            response %in% c("CR", "cr", "Complete Response", "complete response", "CompleteResponse", "completeresponse") ~ "CR",
            response %in% c("PR", "pr", "Partial Response", "partial response", "PartialResponse", "partialresponse", "Hematological Improvement") ~ "PR",
            response %in% c("PD", "pd", "Progressive Disease", "progressive sisease", "ProgressiveDisease", "progressivesisease") ~ "PD",
            response %in% c("SD", "sd", "Stable Disease", "stable disease", "StableDisease", "stabledisease") ~ "SD"
        ))
        if (is.null(Responsecol)) {
            clin <- clin %>% mutate(Response = case_when(
                response %in% c(
                    "CR", "cr", "Complete Response", "complete response", "CompleteResponse", "completeresponse",
                    "PR", "pr", "Partial Response", "partial response", "PartialResponse", "partialresponse",
                    "CR/PR", "cr/pr", "CompleteResponse/PartialResponse", "completeresponse/partialresponse", "CRPR", "crpr",
                    "PR/CR", "pr/cr", "PartialResponse/CompleteResponse", "partialresponse/completeresponse", "PRCR", "prcr",
                    "Yes", "Y", "yes", "YES", "responder", "Hematological Improvement"
                ) ~ "R",
                response %in% c(
                    "PD", "pd", "Progressive Disease", "progressive sisease", "ProgressiveDisease", "progressivesisease",
                    "SD", "sd", "Stable Disease", "stable disease", "StableDisease", "stabledisease",
                    "SD/PD", "sd/pd", "ProgressiveDisease/StableDisease", "progressivedisease/stabledisease", "SDPD", "sdpd",
                    "PD/SD", "pd/sd", "StableDisease/ProgressiveDisease", "stabledisease/progressivedisease", "PDSD", "pdsd",
                    "No", "N", "no", "NO", "non-responder"
                ) ~ "NoR"
            ))
        }
    }
    # clin <- clin %>% filter(time > 0 & status != "NA" & status != "")
    return(clin)
}
