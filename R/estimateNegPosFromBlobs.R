# CytoPb helper function

# Identify negative and positive channel values from rough blobs of signal.
# There is no cell segmentation: each blob is just a peak of the blurred channel.
# Peaks are found in negative areas too (noise), so their brightnesses are split
# into a negative and a positive group. Using the brightness of many blobs,
# rather than a fraction of the image maximum, means that a bit of bright debris
# does not set the range, and that a channel can have no positives at all.

# Fit 1 and 2 normal distributions to x by EM and compare them.
# Returns the probability of each x being in the upper group, the separation of
# the groups in standard deviations, and the BIC improvement of 2 groups over 1.
fitTwoGroups <- function(x, iterations = 200){
  n <- length(x)
  min_sd <- max(sd(x) / 20, 1e-6)    # stops a group collapsing onto one cell

  loglik1 <- sum(dnorm(x, mean(x), max(sd(x), min_sd), log = TRUE))
  best <- NULL
  for(split in quantile(x, c(0.5, 0.75, 0.9, 0.97))){   # several starts, for rare positives
    upper <- as.numeric(x > split)
    if(sum(upper) < 2 || sum(1 - upper) < 2) next
    loglik <- -Inf
    for(k in 1:iterations){
      w <- c(sum(1 - upper), sum(upper)) / n
      if(min(w) * n < 1) break
      m <- c(sum(x * (1 - upper)), sum(x * upper)) / (w * n)
      s <- pmax(sqrt(c(sum((1 - upper) * (x - m[1])^2), sum(upper * (x - m[2])^2)) / (w * n)), min_sd)
      l1 <- log(w[1]) + dnorm(x, m[1], s[1], log = TRUE)
      l2 <- log(w[2]) + dnorm(x, m[2], s[2], log = TRUE)
      top <- pmax(l1, l2)
      total <- top + log(exp(l1 - top) + exp(l2 - top))
      upper <- exp(l2 - total)
      if(sum(total) - loglik < 1e-6 * n) break
      loglik <- sum(total)
    }
    if(is.finite(loglik) && m[2] > m[1] && (is.null(best) || loglik > best$loglik)){
      best <- list(loglik = loglik, upper = upper, mean = m, sd = s)
    }
  }
  if(is.null(best)) return(NULL)

  # a wide group can claim both tails, so only cells above the lower mean can be upper
  best$upper[x < best$mean[1]] <- 0
  best$separation <- (best$mean[2] - best$mean[1]) / sqrt(mean(best$sd^2))
  best$bic_gain <- 2 * (best$loglik - loglik1) - 3 * log(n)
  best
}

# image is a Cytoimagelist
# channel is a name of a channel
# sigma is the blurring in pixels, as in script 2
# positive_quantile sets the positive value from the brightness of the positive
# blobs, lower assigns more positive signal
# returns c(negative value, positive value) in the original image units, the
# positive value is NA if no positive blobs are found.
estimateNegPosFromBlobs <- function(image, channel, sigma = 10, positive_quantile = 0.25,
                                    min_blobs = 20, min_positive_blobs = 3,
                                    min_separation = 2, min_fold = 1.5, min_fold_background = 3){

  img <- image@listData[[1]][,,channel]
  # same blurring as in script 2, as these values will be applied to that image
  img_blur <- as.array(gblur(img, sigma = sigma, boundary = 0)) * 2^16
  if(max(img_blur) <= 0) return(c(NA, NA))

  # blobs are the local maxima
  scaled <- img_blur / max(img_blur)
  local_max <- as.array(dilate(scaled, makeBrush(2 * sigma + 1, shape = "disc")))
  peaks <- img_blur[scaled >= local_max - 1e-12 & scaled > 0]
  if(length(peaks) < min_blobs) return(c(NA, NA))

  # A few extreme blobs (debris, antibody aggregates) must not become the
  # positive group, so limit them to the value of the next brightest blob
  peaks <- pmin(peaks, sort(peaks, decreasing = TRUE)[min_positive_blobs])

  # log scale, as expression varies by multiples. The offset stops the noise
  # in near-zero values being stretched out.
  fit <- fitTwoGroups(log(peaks + max(median(peaks), 1e-3 * max(peaks))))
  if(!is.null(fit)){
    positive <- fit$upper > 0.5
    if(sum(positive) >= min_positive_blobs && any(!positive)){
      negative_peak <- median(peaks[!positive])
      posv <- as.vector(quantile(peaks[positive], positive_quantile))
      if(fit$bic_gain > 0 && fit$separation >= min_separation && posv > min_fold * negative_peak){
        return(c(median(img_blur[img_blur <= negative_peak]), posv))
      }
    }
  }

  # One group of blobs. They are all positive (e.g. DNA) if much brighter than
  # the darkest areas, otherwise assume they are all negative.
  background <- as.vector(quantile(img_blur, 0.1))
  if(median(peaks) > min_fold_background * background){
    return(c(background, as.vector(quantile(peaks, positive_quantile))))
  }
  c(median(img_blur), NA)
}
