library(tidyverse)
library(readr)

load("../../../Github/mectx/vignettes/all_sorted_Candida_EC_clinical.RData")

Endo_meta<- candidaaad_dall
rm(candidaaad_dall)

Endo_meta<- Endo_meta %>% dplyr::rename(AvatarKey = `AvatarKey (Patient ID)`)

Medication<- bind_rows(read.csv("/fs/ess/PDE0023/microbiomeRIG/2023_11_30/Clinical_Data/20PRJ060OSU_NormalizedFiles/20PRJ060OSU_20230620_Medications_V4.csv"),
                       read.csv("/fs/ess/PDE0023/microbiomeRIG/2024_05_01/20PRJ060OSU_NormalizedFiles/20PRJ060OSU_20240221_Medications_V4.csv")) %>%
  select(AvatarKey,Medication,MedLineRegimen,AgeAtMedStart,AgeAtMedStop) %>% filter(AvatarKey %in% Endo_meta$AvatarKey)

Drug_annotation<- readxl::read_xlsx("/fs/ess/PAS1695/projects/exotho/data/ORIEN_Medication_List_v2_20240503.xlsx") %>%
  select(-1)

# Create treatment_group in Drug_annotation
drug_map <- Drug_annotation %>%
  mutate(treatment_group = case_when(
    Immunotherapy == "yes" ~ "IO",
    `Monoclonal Antibodies` == "yes" ~ "IO",
    Chemotherapy == "yes" ~ "Chemo",
    `Small Molecule` == "yes" ~ "Small_Molecule",
    `Hormone Therapy` == "yes" ~ "Hormone",
    Targeted == "yes" ~ "Targeted",
    Ancillary == "yes" ~ "Ancillary",
    `Radioactive Isotope` == "yes" ~ "Radio_Iso",
    Oncologic == "yes" ~ "Onco_drug",
    TRUE ~ "Other"
  )) %>%
  select(Medication, treatment_group) %>%
  dplyr::rename(drug_name = Medication)

colnames(drug_map)[1]<- "Medication"


### Incorporating Radiation Start and end time 
Radiation <- bind_rows(read.csv("/fs/ess/PDE0023/microbiomeRIG/2023_11_30/Clinical_Data/20PRJ060OSU_NormalizedFiles/20PRJ060OSU_20230620_Radiation_V4.csv"),
                       read.csv("/fs/ess/PDE0023/microbiomeRIG/2024_05_01//20PRJ060OSU_NormalizedFiles/20PRJ060OSU_20240221_Radiation_V4.csv")) %>% 
  filter(AvatarKey %in% Endo_meta$AvatarKey) %>% select(AvatarKey, AgeAtRadiationStart,AgeAtRadiationStop,RadiationTherapyInd) %>% mutate(AgeAtRadiationStart = as.numeric(AgeAtRadiationStart),
                                                                                                                          AgeAtRadiationStop = as.numeric(AgeAtRadiationStop)) %>%
  group_by(AvatarKey) %>%
  arrange(AgeAtRadiationStart) %>%  # Ensure it's sorted by age
  slice_min(order_by = AgeAtRadiationStart, n = 1, with_ties = FALSE) %>%  # Keep the first diagnosis
  ungroup()

## Separating status column
Endo_meta <- Endo_meta %>%
  mutate(
    Status = as.numeric(gsub(":.*", "", OverallSurvivalStatus))
  )

Prim_met <- bind_rows(read.csv("/fs/ess/PDE0023/microbiomeRIG/2023_11_30/Clinical_Data/20PRJ060OSU_NormalizedFiles/20PRJ060OSU_20230620_ClinicalMolLinkage_V4.csv"),
                      read.csv("/fs/ess/PDE0023/microbiomeRIG/2024_05_01//20PRJ060OSU_NormalizedFiles/20PRJ060OSU_20240221_ClinicalMolLinkage_V4.csv")) %>% 
  filter(RNASeq %in% Endo_meta$sample) %>% select(ORIENAvatarKey,SpecimenSiteOfOrigin,SpecimenSiteOfCollection,Primary.Met, Age.At.Specimen.Collection) %>% dplyr::rename(AvatarKey = ORIENAvatarKey, Primary_Met = Primary.Met) %>%
  mutate(Age.At.Specimen.Collection = as.numeric(Age.At.Specimen.Collection))

Endo_metaupdated<- Endo_meta %>% left_join(Prim_met, by ="AvatarKey") %>%
  unique()

write_csv(Endo_metaupdated, "Updated_metadata.csv")




Time_status<- Endo_metaupdated %>% left_join(Radiation, by="AvatarKey") %>%
  select(sample, 
         AvatarKey,
         diagsurvtime,
         Status,
         Age.At.Specimen.Collection,
         AgeAtLastContact,
         AgeAtRadiationStart, 
         AgeAtRadiationStop,
         RadiationTherapyInd)


###  Some joining of files to make proper medication file.

med_annotated <- Medication %>%
  left_join(drug_map, by = "Medication")

med_annotated<- Time_status %>% left_join(med_annotated,by="AvatarKey")

med_annotated<- med_annotated %>% select(sample, AvatarKey,Age.At.Specimen.Collection,
                                         AgeAtLastContact,
                                         diagsurvtime,Status, Medication,
                                         treatment_group,AgeAtMedStart, 
                                         AgeAtMedStop,
                                         AgeAtRadiationStart, 
                                         AgeAtRadiationStop,
                                         RadiationTherapyInd)

med_annotated<- med_annotated %>% mutate(
  AgeAtMedStart = as.numeric(AgeAtMedStart),
  AgeAtMedStop = as.numeric(AgeAtMedStop)
)


df <- med_annotated %>%
  filter(!is.na(AgeAtMedStart)) %>%
  mutate(
    Age.At.Specimen.Collection = as.numeric(Age.At.Specimen.Collection),
    AgeAtMedStart              = as.numeric(AgeAtMedStart),
    AgeAtMedStop               = as.numeric(AgeAtMedStop),
    AgeAtLastContact           = as.numeric(AgeAtLastContact),
    AgeAtMedStop               = if_else(is.na(AgeAtMedStop), AgeAtLastContact, AgeAtMedStop),
    AgeAtTreatmentStart.mod    = pmax(Age.At.Specimen.Collection, AgeAtMedStart, na.rm = TRUE),
    stop_before_start          = !is.na(AgeAtMedStop) & AgeAtMedStop <= AgeAtTreatmentStart.mod
  ) %>%
  { 
    n_dropped <- sum(.$stop_before_start, na.rm = TRUE)
    if (n_dropped > 0) message(sprintf(
      "[df] Dropping %d medication row(s) where stop <= start.", n_dropped
    ))
    .
  } %>%
  filter(!is.na(AgeAtMedStop), !stop_before_start) %>%
  select(-AgeAtRadiationStart, -AgeAtRadiationStop,-RadiationTherapyInd, -stop_before_start)


# Step 1: Build radiation_df with only the valid radiation entries
radiation_df <- Time_status %>%
  filter(RadiationTherapyInd == "Yes", !is.na(AgeAtRadiationStart)) %>%
  transmute(
    sample                     = sample,
    AvatarKey                  = AvatarKey,
    Age.At.Specimen.Collection = as.numeric(Age.At.Specimen.Collection),
    AgeAtLastContact           = as.numeric(AgeAtLastContact),
    Medication                 = "Radiation",
    treatment_group            = "Radiation",
    AgeAtMedStart              = as.numeric(AgeAtRadiationStart),
    AgeAtRadiationStop_num     = as.numeric(AgeAtRadiationStop)
  ) %>%
  mutate(
    AgeAtMedStop = if_else(is.na(AgeAtRadiationStop_num), AgeAtLastContact, AgeAtRadiationStop_num),
    AgeAtTreatmentStart.mod = pmax(Age.At.Specimen.Collection, AgeAtMedStart, na.rm = TRUE),
    stop_imputed_flag = AgeAtMedStop <= AgeAtTreatmentStart.mod
  ) %>%
  {
    n_flagged <- sum(.$stop_imputed_flag, na.rm = TRUE)
    if (n_flagged > 0) message(sprintf(
      "[radiation_df] Dropping %d record(s) where stop <= start (EHR data entry error).",
      n_flagged
    ))
    .
  } %>%
  filter(!is.na(AgeAtTreatmentStart.mod), !stop_imputed_flag) %>%
  select(-AgeAtRadiationStop_num, -stop_imputed_flag)

## Combining the medication and radiation file

Modified_medication <- bind_rows(df, radiation_df) %>% unique()

##############

write_rds(Modified_medication,"Endo_Medication_NSCLCORIEN.rds")






