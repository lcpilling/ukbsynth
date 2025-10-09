# --- Continuous example (CRP)
crp <- simulate_ukb_field(30710, N = 100000)
hist(crp$data, breaks = 200, main = "Synthetic CRP", col = "skyblue")

# --- Categorical example (Job status)
job <- simulate_ukb_field(23047, N = 10000)
head(job$data)

table(job$data$meaning)
