#system('ls *txt|parallel python3 clean_autobod.py {}') # only necessary if capturing data on windows machine

# load packages
if (!require("pacman")) install.packages("pacman") # for rapid install if not in library

pacman::p_load("pracma", 'segmented')


###########################
path <- './darkRemin/raw/AutoBOD/'
f.list <- list.files(path = path,
                     pattern = 'autoBOD.txt',
                     ignore.case = F)


calc_air_sat <- function(phase, IRBotT){
  
  cal0 <-  60.21 #B6
  cal100 <-  27.42 #B7
  airpres <-  981 #B8
  T0 <-  20 #E6
  T100 <-  20 #E7
  dF_k <-  -0.0847 #B12
  f1 <-  0.833 #B11
  dksv_k <-  0.000416 #B13
  m <-  34 #B14
  
  tan_psi0_t100 <-  tand(((cal0+dF_k*(T100-T0)))*pi/180) #D11
  tan_psi100_t100  <-  tand(cal100*pi/180) #D13
  
  A <-  tan_psi100_t100/tan_psi0_t100*1/m*100^2 #F11
  B <-  tan_psi100_t100/tan_psi0_t100*100+tan_psi100_t100/tan_psi0_t100*100/m-f1*100/m-100+f1*100 #F12
  C <-  tan_psi100_t100/tan_psi0_t100-1 #F13
  
  ksv_t100 <-  (-B+sqrt(B^2-4*A*C))/(2*A) #H11
  return(as.numeric(-((tand(phase*pi/180))/(tand((cal0+(dF_k*(IRBotT-T0)))*pi/180))*(ksv_t100+(dksv_k*(IRBotT-T100)))+(tand(phase*pi/180))/(tand((cal0+(dF_k*(IRBotT-T0)))*pi/180))*1/m*(ksv_t100+(dksv_k*(IRBotT-T100)))-f1*1/m*(ksv_t100+(dksv_k*(IRBotT-T100)))-(ksv_t100+(dksv_k*(IRBotT-T100)))+f1*(ksv_t100+(dksv_k*(IRBotT-T100))))+(sqrt(((((tand(phase*pi/180))/(tand((cal0+(dF_k*(IRBotT-T0)))*pi/180))*(ksv_t100+(dksv_k*(IRBotT-T100)))+(tand(phase*pi/180))/(tand((cal0+(dF_k*(IRBotT-T0)))*pi/180))*1/m*(ksv_t100+(dksv_k*(IRBotT-T100)))-f1*1/m*(ksv_t100+(dksv_k*(IRBotT-T100)))-(ksv_t100+(dksv_k*(IRBotT-T100)))+f1*(ksv_t100+(dksv_k*(IRBotT-T100))))^2))-4*((tand(phase*pi/180))/(tand((cal0+(dF_k*(IRBotT-T0)))*pi/180))*1/m*((ksv_t100+(dksv_k*(IRBotT-T100)))^2))*((tand(phase*pi/180))/(tand((cal0+(dF_k*(IRBotT-T0)))*pi/180))-1))))/(2*((tand(phase*pi/180))/(tand((cal0+(dF_k*(IRBotT-T0)))*pi/180))*1/m*((ksv_t100+(dksv_k*(IRBotT-T100)))^2))))} #oxygen = airsat*20.9/100

calc_o2_conc <- function(airsat, IRBotT){
  
  cal0 <-  60.21 #B6
  cal100 <-  27.42 #B7
  airpres <-  981 #B8
  T0 <-  20 #E6
  T100 <-  20 #E7
  dF_k <-  -0.0847 #B12
  f1 <-  0.833 #B11
  dksv_k <-  0.000416 #B13
  m <-  34 #B14
  
  tan_psi0_t100 <-  tand(((cal0+dF_k*(T100-T0)))*pi/180) #D11
  tan_psi100_t100  <-  tand(cal100*pi/180) #D13
  
  A <-  tan_psi100_t100/tan_psi0_t100*1/m*100^2 #F11
  B <-  tan_psi100_t100/tan_psi0_t100*100+tan_psi100_t100/tan_psi0_t100*100/m-f1*100/m-100+f1*100 #F12
  C <-  tan_psi100_t100/tan_psi0_t100-1 #F13
  
  ksv_t100 <-  (-B+sqrt(B^2-4*A*C))/(2*A) #H11
  
  return(((airpres-exp(52.57-6690.9/(273.15+IRBotT)-4.681*log(273.15+IRBotT)))/1013)*
           airsat/100.*0.2095*(48.998-1.335*IRBotT+0.02755*IRBotT^2-
                                 0.000322*IRBotT^3+0.000001598*IRBotT^4)*32/22.414)
}

columns <- c('amplitude',
             'phase',
             'O2',
             'error_code',
             'position',
             'bottle_number',
             'sample_number',
             'date',
             'elapsed_time',
             'T_internal',
             'T_bottle',
             'steps',
             'light_level',
             'serial_number',
             'voltage')

output.path<- paste0(path, './darkRemin/analysis/autoBOD/')

for(f in f.list){
  name <- sub('.txt', '', f)
  name <- paste0(path, name)
  
  data <- read.table(paste0(name, '.txt'), header = F, col.names = columns)
  #data <- read.csv(paste0(name, '.clean.csv'), header = F, sep = ',', col.names = columns) # use this if you ran clean_autobod.py
  data <- data[data$error_code %in% c(1,5),]
  data$elapsed_date_time <- paste(data$date, data$elapsed_time)
  data$elapsed_date_time <- strptime(data$elapsed_date_time, format = '%d %H:%M:%S')
  day1_times <- data$elapsed_date_time[which(data$date == 1)]
  init_time <- day1_times[order(day1_times, decreasing = F)[1]]
  data$elapsed_time_decimal <- as.numeric(data$elapsed_date_time - init_time)/60 # minutes is necessary for binning into time steps
  
  data$air_sat <- calc_air_sat(data$phase/100, data$T_bottle)
  data$o2_calc <- calc_o2_conc(data$air_sat, data$T_bottle)
  data$o2_calc <- data$o2_calc * 31.25 # Conversion factor in Dan's code, not sure what it's for
  
  ## eliminate data where T is more than 1 SD from mean
  data <- data[abs(data$T_internal - mean(data$T_internal)) < sd(data$T_internal),]
  
  ## Group data by 10 minute intervals
  data$elapsed_rounded <- round(data$elapsed_time_decimal/10) * 10
  
  r.rate <- as.data.frame(matrix(ncol = 3, nrow = length(unique(data$bottle_number))))
  colnames(r.rate) <- c('Mean', 'Mode', 'Slope')
  row.names(r.rate) <- unique(data$bottle_number)
  
  #### calculate DO consumption ####
  
  pdf(paste0(name, '.pdf'),
      width = 6,
      height = 6)
  
  for(bottle in sort(unique(data$bottle_number), decreasing = F)){
    temp <- data[data$bottle_number == bottle,]
    
    temp.round <- as.data.frame(as.matrix(tapply(temp$o2_calc, temp$elapsed_rounded, FUN = mean)))
    colnames(temp.round) <- c('o2_calc')
    temp.round$min <- as.numeric(row.names(temp.round))
    
    # Initial linear model
    # We want to look for when the curve is linearly decreasing and extract the slope
    # We are using segmented to identify breakpoints where the slope changes so that we can identify the most negative slope
    temp.model <- lm(o2_calc ~ min, data = temp.round)
    
    # Nested tryCatch: try npsi=2, then npsi=1, then full curve ---
    # npsi is the number of breakpoints that segmented is looking for
    seg.result <- tryCatch({
      list(model = segmented(temp.model, seg.Z = ~min, npsi = 2), npsi = 2)
    }, error = function(e) {
      tryCatch({
        list(model = segmented(temp.model, seg.Z = ~min, npsi = 1), npsi = 1)
      }, error = function(e) {
        NULL
      })
    })
    
    # This section handles when segmented does find any breakpoints (either 1 or 2)
    if(!is.null(seg.result)){
      bp <- seg.result$model$psi[, "Est."] # This is identifying the breakpoints from the model bp[1] and bp[2] are breakpoints 1 and 2 respectively
      
      if(seg.result$npsi == 2){
        segments <- list(
          seg1 = temp.round[temp.round$min < bp[1], ],
          seg2 = temp.round[temp.round$min >= bp[1] & temp.round$min <= bp[2], ],
          seg3 = temp.round[temp.round$min > bp[2], ]
        )
      } else {
        segments <- list(
          seg1 = temp.round[temp.round$min <= bp[1], ],
          seg2 = temp.round[temp.round$min > bp[1], ]
        )
      }
      
      seg.models <- lapply(segments, function(seg){
        if(nrow(seg) >= 3) lm(o2_calc ~ min, data = seg) else NULL
      })
      
      slopes <- sapply(seg.models, function(m){
        if(!is.null(m)) coef(m)[2] else NA
      })
      
      slopes_negative <- ifelse(slopes < 0, slopes, NA)
      best_seg <- which.min(slopes_negative)
      
      if(length(best_seg) == 0 || all(is.na(slopes_negative))){
        warning(paste("Bottle", bottle, "- no negative slope found, using full curve"))
        temp.model.linear <- temp.model
        linear_slope <- coef(temp.model)[2]
        bp1 <- NA
        bp2 <- NA
      } else {
        temp.model.linear <- seg.models[[best_seg]]
        linear_slope <- slopes[best_seg]
        bp1 <- min(segments[[best_seg]]$min)
        bp2 <- max(segments[[best_seg]]$min)
      }
      
    } else {
      # Full curve fallback
      warning(paste("Segmented fit failed for bottle", bottle, "- using full curve"))
      temp.model.linear <- temp.model
      linear_slope <- coef(temp.model)[2]
      bp1 <- NA
      bp2 <- NA
    }
    
    # making the plots so we can make sure that the segmented is identifying the correct curve
    plot(temp.round$min, temp.round$o2_calc,
         ylab = 'o2_calc',
         xlab = 'Minutes',
         main = paste('Bottle', bottle, 
                      if(is.null(seg.result)) '(full curve fallback)' 
                      else paste0('(npsi=', seg.result$npsi, ')')))
    
    # Full segmented fit in grey
    if(!is.null(seg.result)) plot(seg.result$model, add = TRUE, col = 'grey')
    
    # Linear drawdown segment in red
    abline(temp.model.linear, col = 'red', lwd = 2)
    
    # Vertical lines at breakpoints — note these are vertical not y-intercept
    if(!is.na(bp1)) abline(v = bp1, col = 'blue', lty = 2, lwd = 1.5)
    if(!is.na(bp2)) abline(v = bp2, col = 'blue', lty = 2, lwd = 1.5)
    
    legend('topright',
           legend = c('Linear segment', 'Breakpoints'),
           col = c('red', 'blue'),
           lty = c(1, 2))
    
    # Store results
    r.rate[paste0(bottle), 'Slope'] <- linear_slope * 60
    r.rate[paste0(bottle), 'BP1_min'] <- bp1
    r.rate[paste0(bottle), 'BP2_min'] <- bp2
  }
  
  dev.off()
  
  r.rate$bottle <- row.names(r.rate)
  
  write.csv(r.rate, file = paste0(name, '_rates.csv'), row.names = F, quote = F)
}

