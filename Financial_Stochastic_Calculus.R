#####Stochastic Financial Modelling#####

#Load libraries
library(pracma) 
library(fractaldim) 

#Antithetic Variable Example
set.seed(135)

N <- 10000

# Parameters
S0 <- 100
K <- 110
r <- 0.05
sigma <- 0.20
T <- 1

Z <- rnorm(N/2)

# Original path
ST1 <- S0 * exp((r - 0.5 * sigma^2) * T +
                  sigma * sqrt(T) * Z)

# Antithetic path
ST2 <- S0 * exp((r - 0.5 * sigma^2) * T -
                  sigma * sqrt(T) * Z)

payoff1 <- pmax(ST1 - K, 0)
payoff2 <- pmax(ST2 - K, 0)

# Average paired payoffs
payoff_av <- (payoff1 + payoff2)/2

price_av <- exp(-r*T) * mean(payoff_av)

se_av <- exp(-r*T) * sd(payoff_av) /
  sqrt(N/2)

price_av
se_av

#Simulating a renewal process
set.seed(135)

# Simulation horizon
T_max <- 20

# Generate inter-arrival times
interarrival <- rgamma(1000,
                       shape = 2,
                       rate = 1)

# Arrival times
arrival_times <- cumsum(interarrival)

# Keep arrivals before horizon
arrival_times <- arrival_times[
  arrival_times <= T_max
]

arrival_times

#Renewal Process For Market Crashes
set.seed(135)

T_max <- 50

interarrival <- rweibull(
  1000,
  shape = 2,
  scale = 3
)

crash_times <- cumsum(interarrival)

crash_times <- crash_times[
  crash_times <= T_max
]

plot(
  c(0, crash_times),
  c(0:length(crash_times)),
  type = "s",
  lwd = 2,
  xlab = "Years",
  ylab = "Number of Crashes",
  main = "Market Crash Renewal Process"
)

#Simulate Expected Count of Events
renewal_count <- function(T_max){
  
  arrivals <- cumsum(
    rgamma(1000,
           shape = 2,
           rate = 1)
  )
  
  sum(arrivals <= T_max)
}

B <- 10000

counts <- replicate(
  B,
  renewal_count(20)
)

mean(counts)

#Simulate Renewal Function
simulate_renewal <- function(T_max,
                             shape,
                             rate){
  
  interarrival <- rgamma(
    10000,
    shape = shape,
    rate = rate
  )
  
  arrivals <- cumsum(interarrival)
  
  arrivals[arrivals <= T_max]
}

set.seed(123)

renewals <- simulate_renewal(
  T_max = 20,
  shape = 2,
  rate = 1
)

renewals 

##Fractal Calulus Example##

#Standard Brownian Motion
set.seed(135)

n <- 1000

increments <- rnorm(n)

# cumulative process
price <- cumsum(increments)

plot(price,
     type = "l",
     col = "blue",
     main = "Simulated Financial Path")

#Introduce persistence
set.seed(135)

n <- 1000

noise <- rnorm(n)

x <- numeric(n)

for(i in 2:n){
  x[i] <- 0.95 * x[i-1] + noise[i]
}

plot(cumsum(x),
     type = "l",
     col = "red",
     main = "Persistent Fractal-Like Path")

#Hurst Exponent
#Values higher than 0.5 indicate that there is no memory and follows 
#a brownian motion
hurstexp(price)