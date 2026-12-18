require(readr)
require(dplyr)
require(tidyr)
require(stringr)
require(stringi)
require(lubridate)
require(magrittr)

########################################
###this part handles importing data
########################################

###get all files in the directory

list_of_files <- list.files(path = ".", full.names = TRUE,recursive = TRUE)

###select only the correct files

sprawdz_plik <- function(path){
  result = str_detect(read_file(path), "PRL_test_80_20_5s_ITI_Pellet_fan") & str_detect(path, ".txt") 
  return(result)
}

list_of_files <- list_of_files[which(sapply(list_of_files, sprawdz_plik))]



###get a file
###the function gets one file, splits it into sessions and extracts the session


wszystkie <- sapply(list_of_files, read_file) %>% 
  str_split("(?=Start Date:)") %>% 
  unlist() %>% 
  str_remove_all("\r") %>%
  str_split("\n")

####leave only items that have Start Date
wszystkie <- wszystkie[str_detect(wszystkie, "Start Date:")]

###############end of data processing

###extract data from file

skonwertuj_tekst <- function(raw_data){
  raw_data <- raw_data[raw_data != ""] ###remove empty items
  Start_date = mdy(str_sub(raw_data[1], start = 13, end = -1L))
  End_date = mdy(str_sub(raw_data[2], start = 11, end = -1L))
  Subject = str_sub(raw_data[3], start = 10, end = -1L)
  Experiment = str_sub(raw_data[4], start = 13, end = -1L)
  Group = str_sub(raw_data[5], start = 8, end = -1L)
  Box = str_sub(raw_data[6], start = 6, end = -1L)
  Start_time = str_sub(raw_data[7], start = 13, end = -1L)
  End_time = str_sub(raw_data[8], start = 11, end = -1L)
  MSN = str_sub(raw_data[9], start = 6, end = -1L)
  Timer_end = as.numeric(str_squish(str_sub(raw_data[11], start = 3, end = -1L)))
  Total_trials = as.numeric(str_squish(str_sub(raw_data[13], start = 3, end = -1L)))
  Reversal_counter = as.numeric(str_squish(str_sub(raw_data[14], start = 3, end = -1L)))
  Trials_to_reverse = as.numeric(str_squish(str_sub(raw_data[15], start = 3, end = -1L)))
  
  Events_start <- which(str_detect(raw_data, "N:"))[-1L] + 1  
  Events_end <- which(str_detect(raw_data, "O:")) - 1 ###last match
  
  ###merge all lines from the array, remove empty elements
  All_events <- stri_remove_empty(unlist(str_split(paste(raw_data[Events_start:Events_end]), " "))) 
  
  ###remove line numbers, convert to numbers
  All_events <- as.numeric(All_events[!str_detect(All_events, ":")])
  
  ###convert to data frame, time, trial, lever, event
  All_events <- as.data.frame(matrix(All_events, ncol = 4, byrow = TRUE))
  colnames(All_events) <- c("Time", "Trial", "Correct_lever", "Event")
  
  All_events$Event <- as.character(All_events$Event) #I had difficulties with reframe, probably unnecessary
  
  Raw_events <- cbind(Start_date, End_date, Subject, Experiment, 
                      Group, Box, Start_time, End_time, MSN, Timer_end, Total_trials,
                      Reversal_counter, Trials_to_reverse, All_events)
  
  return(Raw_events)
}

###now a function that converts raw events to just a list of choices with time stamps


Raw_events <- do.call(rbind, lapply(wszystkie, skonwertuj_tekst))


Trial_by_Trial <- reframe(group_by(Raw_events, Start_date, Start_time, Subject, Group, Box, Trial, Correct_lever),
                          Trial_start = Time[which(Event == "11")],
                          Correct_choice = "5" %in% Event,
                          Lever_pressed = ifelse(Correct_choice, Correct_lever, abs(Correct_lever - 2) + 1),
                          Reward = as.numeric("10" %in% Event),
                          Omission = as.numeric("7" %in% Event),
                          Reward_time = Time[which(Event %in% c("10","20"))])


##############Dates for the experimental intervals
##############This a primitive way to split the results into experimental phases


alfaA <- interval(ymd("2023-05-25"), ymd("2023-06-07"))
alfaB <- interval(ymd("2023-06-29"), ymd("2023-07-01"))
alfaC <- interval(ymd("2023-07-14"), ymd("2023-07-16"))

betaA <- interval(ymd("2023-12-08"), ymd("2023-12-21"))
betaB <- interval(ymd("2024-01-23"), ymd("2024-01-25"))
betaC <- interval(ymd("2024-02-07"), ymd("2024-02-09"))
betaD <- interval(ymd("2024-02-12"), ymd("2024-02-23"))

gammaA <- interval(ymd("2024-05-06"), ymd("2024-05-20"))
gammaB <- interval(ymd("2024-06-11"), ymd("2024-06-13"))
gammaC <- interval(ymd("2024-06-26"), ymd("2024-06-28"))


experimental_dates <- c(alfaA = alfaA , alfaB = alfaB, alfaC = alfaC,
                        betaA = betaA , betaB = betaB, betaC = betaC, betaD = betaD,
                        gammaA = gammaA, gammaB = gammaB, gammaC = gammaC)


Trial_by_Trial <- mutate(group_by(Trial_by_Trial, Start_date, Start_time, Subject, Group, Box, Trial, Correct_lever),
       Experiment = names(experimental_dates)[which(Start_date %within% experimental_dates)])



###############################
###correct session order
###remove ommissions
############################

Trial_by_Trial <- Trial_by_Trial[order(Trial_by_Trial$Experiment, 
                                       Trial_by_Trial$Subject, 
                                       Trial_by_Trial$Start_date, 
                                       Trial_by_Trial$Trial), ]

Trial_by_Trial <- filter(Trial_by_Trial, Omission == FALSE)

##############################################################
####optimize model
##############################################################

###simple q-learning, one alpha, one beta


simple_RL <- function(parameters, data){
  
  Q1 = 0
  Q2 = 0
  LLM = 0
  alpha = parameters[1]
  beta = parameters[2]
  
  
  for (i in 1:nrow(data)){
    
    
    choice_1 = exp(beta * Q1)/(exp(beta * Q1) + exp(beta * Q2))
    choice_2 = exp(beta * Q2)/(exp(beta * Q1) + exp(beta * Q2))
    
    actual_choice = data$Lever_pressed[i]
    reward_value = data$Reward[i]
    
    LLM =     ifelse(actual_choice == 1,
                     LLM + (-log10(choice_1)),
                     LLM + (-log10(choice_2)))
    
    if(actual_choice == 1) {
      Q1 = Q1 + alpha*(reward_value - Q1)}else{
        Q2 = Q2 + alpha*(reward_value - Q2)}
  }
  return(LLM)
}

###two alphas, one beta

two_alphas_RL <- function(parameters, data){
  
  Q1 = 0
  Q2 = 0
  LLM = 0
  alphaplus = parameters[1]
  alphaminus = parameters[2]
  beta = parameters[3]
  
  
  for (i in 1:nrow(data)){
    
    
    choice_1 = exp(beta * Q1)/(exp(beta * Q1) + exp(beta * Q2))
    choice_2 = exp(beta * Q2)/(exp(beta * Q1) + exp(beta * Q2))
    
    actual_choice = data$Lever_pressed[i]
    reward_value = data$Reward[i]
    
    LLM =     ifelse(actual_choice == 1,
                     LLM + (-log10(choice_1)),
                     LLM + (-log10(choice_2)))
    
    if(actual_choice == 1 & reward_value == 1) {
      Q1 = Q1 + alphaplus*(reward_value - Q1)}
    
    if(actual_choice == 1 & reward_value == 0) {
      Q1 = Q1 + alphaminus*(reward_value - Q1)}
    
    if(actual_choice == 2 & reward_value == 1) {
      Q2 = Q2 + alphaplus*(reward_value - Q2)}
    
    if(actual_choice == 2 & reward_value == 0) {
      Q2 = Q2 + alphaminus*(reward_value - Q2)}
    
    
  }
  return(LLM)
}


###fictitious

fictitious <- function(parameters, data){

  Q1 = 0
  Q2 = 0
  LLM = 0
  alphaplus = parameters[1]
  alphaminus = parameters[2]
  alphaficplus = parameters[3]
  alphaficminus = parameters[4]
  beta = parameters[5]


  for (i in 1:nrow(data)){


    choice_1 = exp(beta * Q1)/(exp(beta * Q1) + exp(beta * Q2))
    choice_2 = exp(beta * Q2)/(exp(beta * Q1) + exp(beta * Q2))

    actual_choice = data$Lever_pressed[i]
    reward_value = data$Reward[i]

    LLM =     ifelse(actual_choice == 1,
                     LLM + (-log10(choice_1)),
                     LLM + (-log10(choice_2)))

    if(actual_choice == 1 & reward_value == 1) {
      Q1 = Q1 + alphaplus*(reward_value - Q1)
      Q2 = Q2 + alphaficplus*(0 - Q2) ###opposite of reward http://if-pan.krakow.pl/assets/files/d7ee42e24b7298332560628959bb9cc8.pdf page 28
      }

    if(actual_choice == 1 & reward_value == 0) {
      Q1 = Q1 + alphaminus*(reward_value - Q1)
      Q2 = Q2 + alphaficminus*(1 - Q2)
      }

    if(actual_choice == 2 & reward_value == 1) {
      Q2 = Q2 + alphaplus*(reward_value - Q2)
      Q1 = Q1 + alphaficplus*(0 - Q1)
      }

    if(actual_choice == 2 & reward_value == 0) {
      Q2 = Q2 + alphaminus*(reward_value - Q2)
      Q1 = Q1 + alphaficminus*(1 - Q1)
      }
  }
  return(LLM)
}


###creating starting parameter data frame

alpha.values <- seq(0.2, 0.8, by = 0.2)
beta.values <- seq(0.1, 3.1, by = 0.5)

parameters_single_alpha <- expand_grid(alpha.values, beta.values)

###two alphas

alphaplus.values <- seq(0.2, 0.8, by = 0.2)
alphaminus.values <- seq(0.2, 0.8, by = 0.2)
beta.values <- seq(0.1, 3.1, by = 0.5)

parameters_two_alphas <- expand_grid(alphaplus.values, alphaminus.values, beta.values)


###fictitious

alphaplus.values <- seq(0.2, 0.8, by = 0.2)
alphaminus.values <- seq(0.2, 0.8, by = 0.2)
alphaficplus.values <- seq(0.2, 0.8, by = 0.2)
alphaficminus.values <- seq(0.2, 0.8, by = 0.2)
beta.values <- seq(0.1, 3.1, by = 0.5)

parameters_fictitious <- expand_grid(alphaplus.values, alphaminus.values, alphaficplus.values, alphaficminus.values, beta.values)



###calculate all values return the lowest LLM

single_alpha <- function(parameters, data){
  
  results <- data.frame()
  
  for (i in 1:nrow(parameters)){
    optim_result <- optim(par = c(parameters$alpha.values[i], 
                                  parameters$beta.values[i]),
                          method = "L-BFGS-B",
                          lower = c(0, 0),
                          upper = c(1, 5),
                          fn = simple_RL,
                          data = data)
    alpha <- optim_result$par[1]
    beta <- optim_result$par[2]
    LLM <- optim_result$value
    single_result <- cbind(alpha, beta, LLM)
    results <- rbind(results, single_result)
  }
  
  best_fit <- results[which(results$LLM == min(results$LLM))[1], ]
  return(best_fit)
}


#####two alpha model

two_alphas <- function(parameters, data){
  
  results <- data.frame()
  
  for (i in 1:nrow(parameters)){
    optim_result <- optim(par = c(parameters$alphaplus.values[i],
                                  parameters$alphaminus.values[i],
                                  parameters$beta.values[i]),
                          method = "L-BFGS-B",
                          lower = c(0, 0, 0),
                          upper = c(1, 1, 5),
                          fn = two_alphas_RL,
                          data = data)
    alphaplus <- optim_result$par[1]
    alphaminus <- optim_result$par[2]
    beta <- optim_result$par[3]
    LLM <- optim_result$value
    single_result <- cbind(alphaplus, alphaminus, beta, LLM)
    results <- rbind(results, single_result)
  }
  
  best_fit <- results[which(results$LLM == min(results$LLM))[1], ]
  return(best_fit)
}

#####ficititious model

four_alphas_fictitious <- function(parameters, data){

  results <- data.frame()

  for (i in 1:nrow(parameters)){
    optim_result <- optim(par = c(parameters$alphaplus.values[i],
                                  parameters$alphaminus.values[i],
                                  parameters$alphaficplus.values[i],
                                  parameters$alphaficminus.values[i],
                                  parameters$beta.values[i]),
                          method = "L-BFGS-B",
                          lower = c(0, 0, 0, 0, 0),
                          upper = c(1, 1, 1, 1, 5),
                          fn = fictitious,
                          data = data)
    alphaplus <- optim_result$par[1]
    alphaminus <- optim_result$par[2]
    alphaficplus <- optim_result$par[3]
    alphaficminus <- optim_result$par[4]
    beta <- optim_result$par[5]
    LLM <- optim_result$value
    single_result <- cbind(alphaplus, alphaminus, alphaficplus, alphaficminus, beta, LLM)
    results <- rbind(results, single_result)
  }

  best_fit <- results[which(results$LLM == min(results$LLM))[1], ]
  return(best_fit)
}

#####Calculate models, on block at a time

Trial_by_Trial_alfaA <- filter(Trial_by_Trial, Experiment == "alfaA")
Trial_by_Trial_alfaB <- filter(Trial_by_Trial, Experiment == "alfaB")
Trial_by_Trial_alfaC <- filter(Trial_by_Trial, Experiment == "alfaC")

Trial_by_Trial_betaA <- filter(Trial_by_Trial, Experiment == "betaA")
Trial_by_Trial_betaB <- filter(Trial_by_Trial, Experiment == "betaB")
Trial_by_Trial_betaC <- filter(Trial_by_Trial, Experiment == "betaC")
Trial_by_Trial_betaD <- filter(Trial_by_Trial, Experiment == "betaD")

Trial_by_Trial_gammaA <- filter(Trial_by_Trial, Experiment == "gammaA")
Trial_by_Trial_gammaB <- filter(Trial_by_Trial, Experiment == "gammaB")
Trial_by_Trial_gammaC <- filter(Trial_by_Trial, Experiment == "gammaC")

alfaA <- split(Trial_by_Trial_alfaA, f = Trial_by_Trial_alfaA$Subject)
alfaB <- split(Trial_by_Trial_alfaB, f = Trial_by_Trial_alfaB$Subject)
alfaC <- split(Trial_by_Trial_alfaC, f = Trial_by_Trial_alfaC$Subject)

betaA <- split(Trial_by_Trial_betaA, f = Trial_by_Trial_betaA$Subject)
betaB <- split(Trial_by_Trial_betaB, f = Trial_by_Trial_betaB$Subject)
betaC <- split(Trial_by_Trial_betaC, f = Trial_by_Trial_betaC$Subject)
betaD <- split(Trial_by_Trial_betaD, f = Trial_by_Trial_betaD$Subject)

gammaA <- split(Trial_by_Trial_gammaA, f = Trial_by_Trial_gammaA$Subject)
gammaB <- split(Trial_by_Trial_gammaB, f = Trial_by_Trial_gammaB$Subject)
gammaC <- split(Trial_by_Trial_gammaC, f = Trial_by_Trial_gammaC$Subject)


####fictitious small

###Calculations were run with separate scripts and on separate computers
###For each set the model was optimized as below



Sys.time()
fictitious_gamma_C <- do.call(rbind, lapply(gammaC, four_alphas_fictitious, parameters = parameters_fictitious)) ###data set, model, starting parameters
write.csv2(fictitious_gamma_C, file = "fictitious_gamma_C.csv")
Sys.time()

### The total number of optimization was 30: 10 data sets, 3 models, a specific set of starting

  

  

