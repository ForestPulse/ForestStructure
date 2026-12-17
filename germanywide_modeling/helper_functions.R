

evaluate <- function(model, on_data = test){
  if (inherits(model, "ranger")) {
    pred <- predict(model, data = on_data)$predictions
    target_var <- model$dependent.variable.name
  } else {
    pred <- predict(model, newdata = on_data)
    target_var <- as.character(formula(model))[[2]]
  }
  obs <- on_data[[target_var]]
  metrics <- c(
    rmse = sqrt(mean((pred - obs)^2, na.rm = T)),
    rrmse = sqrt(mean((pred - obs)^2, na.rm =T)) / mean(obs, na.rm = T),
    mae = mean(abs(pred - obs), na.rm = T),
    bias = mean(pred-obs, na.rm = T),
    r2 = summary(lm(pred~obs))$r.squared
  )
  return(metrics)
}
