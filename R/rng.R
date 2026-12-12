# Bit-exact port of the NumPy random generator used by the plugin:
# numpy.random.default_rng(seed) = Generator(PCG64(SeedSequence(seed))).
# Only the draws the analytics need are ported: raw 64/32-bit outputs, doubles in [0, 1),
# bounded integers (Lemire's method), permutations (Fisher-Yates with masked rejection),
# weighted choice and sampling without replacement (Floyd's algorithm and the tail shuffle).
# All arithmetic is exact in doubles: 32-bit words are split into 16-bit halves and the
# 128-bit PCG state is held as eight 16-bit limbs (least significant first).

.TWO16 <- 65536
.TWO32 <- 4294967296

.u32_mul <- function(a, b) {
  ah <- a %/% .TWO16
  al <- a %% .TWO16
  bh <- b %/% .TWO16
  bl <- b %% .TWO16
  (al * bl + ((ah * bl + al * bh) %% .TWO16) * .TWO16) %% .TWO32
}

.u32_xor <- function(a, b) {
  hi <- bitwXor(as.integer(a %/% .TWO16), as.integer(b %/% .TWO16))
  lo <- bitwXor(as.integer(a %% .TWO16), as.integer(b %% .TWO16))
  hi * .TWO16 + lo
}

.u32_xorshift16 <- function(v) .u32_xor(v, v %/% .TWO16)

# uint32 words of a non-negative integer seed, least significant first (NumPy's
# _int_to_uint32_array); a vector seed is the concatenation of its elements' words.
.seed_words <- function(seed) {
  out <- numeric(0)
  for (s in seed) {
    s <- as.numeric(s)
    if (!is.finite(s) || s < 0 || s != floor(s) || s >= 2^53) {
      stop("A seed must be a non-negative whole number below 2^53.", call. = FALSE)
    }
    if (s == 0) {
      out <- c(out, 0)
    } else {
      while (s > 0) {
        out <- c(out, s %% .TWO32)
        s <- s %/% .TWO32
      }
    }
  }
  out
}

# SeedSequence pool (pool size 4, 32-bit words) and generate_state(4, uint64).
.seed_state <- function(words) {
  init_a <- 0x43b0d7e5
  mult_a <- 0x931e8875
  init_b <- 0x8b51f9dd
  mult_b <- 0x58f38ded
  mix_l <- 0xca01f9dd
  mix_r <- 0x4973f715
  hc <- init_a
  hashmix <- function(v) {
    v <- .u32_xor(v, hc)
    hc <<- .u32_mul(hc, mult_a)
    v <- .u32_mul(v, hc)
    .u32_xorshift16(v)
  }
  mix <- function(x, y) {
    r <- (.u32_mul(mix_l, x) - .u32_mul(mix_r, y)) %% .TWO32
    .u32_xorshift16(r)
  }
  pool <- numeric(4)
  for (i in 1:4) pool[i] <- hashmix(if (i <= length(words)) words[i] else 0)
  for (src in 1:4) {
    for (dst in 1:4) {
      if (src != dst) pool[dst] <- mix(pool[dst], hashmix(pool[src]))
    }
  }
  if (length(words) > 4) {
    for (src in 5:length(words)) {
      for (dst in 1:4) pool[dst] <- mix(pool[dst], hashmix(words[src]))
    }
  }
  hb <- init_b
  out <- numeric(8)
  for (i in 1:8) {
    d <- .u32_xor(pool[(i - 1) %% 4 + 1], hb)
    hb <- .u32_mul(hb, mult_b)
    d <- .u32_mul(d, hb)
    out[i] <- .u32_xorshift16(d)
  }
  out
}

.limbs32 <- function(w) c(w %% .TWO16, w %/% .TWO16)

# 128-bit value from (high 64, low 64), each given as (lo32, hi32).
.u128 <- function(high, low) c(.limbs32(low[1]), .limbs32(low[2]), .limbs32(high[1]), .limbs32(high[2]))

.carry128 <- function(s) {
  for (k in 1:7) {
    s[k + 1] <- s[k + 1] + s[k] %/% .TWO16
    s[k] <- s[k] %% .TWO16
  }
  s[8] <- s[8] %% .TWO16
  s
}

.MULMASK <- local({
  m <- matrix(0, 64, 8)
  for (i in 1:8) for (j in 1:8) if (i + j - 1 <= 8) m[(j - 1) * 8 + i, i + j - 1] <- 1
  m
})

.mul128 <- function(a, b) .carry128(as.vector(as.vector(outer(a, b)) %*% .MULMASK))

.add128 <- function(a, b) .carry128(a + b)

.PCG_MULT <- .u128(c(0x1FC65DA4, 0x2360ED05), c(0x9FCCF645, 0x4385DF64))

.BITW <- 2^(0:31)

.rotr64 <- function(x16, rot) {
  bits <- unlist(lapply(x16, function(v) as.integer(intToBits(v))[1:16]), use.names = FALSE)
  if (rot > 0) bits <- bits[((0:63 + rot) %% 64) + 1]
  c(sum(bits[1:32] * .BITW), sum(bits[33:64] * .BITW))
}

#' NumPy-compatible random generator
#'
#' Creates a generator that reproduces, draw for draw, the stream of
#' `numpy.random.default_rng(seed)` (PCG64 seeded through `SeedSequence`). The plugin's
#' k-means++ seeding, cross-validation folds and silhouette subsamples are drawn from that
#' stream, so this port lets the R functions return the same labels and folds as the
#' plugin for the same seed. It is written in base R with exact integer arithmetic held in
#' doubles; it is slow compared with R's own generators and is meant for the small number
#' of draws these analytics need.
#'
#' The returned object is an environment with the methods
#' `next_uint64()` (a `c(low32, high32)` pair), `next_uint32()`, `random(n)` (doubles in
#' \[0, 1)), `uniform(n, low, high)`, `integers(n, size)` (uniform on `0, ..., n - 1`),
#' `permutation(n)` (a permutation of `0, ..., n - 1`), `choice_p(p)` (one 0-based index
#' drawn with probabilities `p`) and `choice_noreplace(n, size)` (a sample of `size`
#' distinct 0-based indices, in NumPy's order).
#'
#' @param seed A non-negative whole number, or a vector of them (NumPy's
#'   `SeedSequence([a, b, ...])`).
#' @return An environment holding the generator state and its methods.
#' @examples
#' g <- np_rng(42)
#' g$random(3)
#' np_rng(42)$permutation(10)
#' @export
np_rng <- function(seed) {
  st <- .seed_state(.seed_words(seed))
  initstate <- .u128(st[1:2], st[3:4])
  initseq <- .u128(st[5:6], st[7:8])
  g <- new.env(parent = emptyenv())
  g$inc <- .add128(initseq * 2, c(1, rep(0, 7)))
  g$state <- rep(0, 8)
  g$has32 <- FALSE
  g$buf32 <- 0
  step <- function() g$state <- .add128(.mul128(g$state, .PCG_MULT), g$inc)
  step()
  g$state <- .add128(g$state, initstate)
  step()

  g$next_uint64 <- function() {
    step()
    s <- g$state
    .rotr64(bitwXor(as.integer(s[5:8]), as.integer(s[1:4])), s[8] %/% 1024)
  }
  g$next_uint32 <- function() {
    if (g$has32) {
      g$has32 <- FALSE
      return(g$buf32)
    }
    v <- g$next_uint64()
    g$has32 <- TRUE
    g$buf32 <- v[2]
    v[1]
  }
  g$random <- function(n = 1) {
    vapply(seq_len(n), function(i) {
      v <- g$next_uint64()
      (v[2] * 2^21 + v[1] %/% 2^11) / 2^53
    }, numeric(1))
  }
  g$uniform <- function(n = 1, low = 0, high = 1) low + (high - low) * g$random(n)
  # Lemire's bounded draw on [0, rng] (rng < 2^32 - 1), as buffered_bounded_lemire_uint32.
  g$lemire <- function(rng) {
    excl <- rng + 1
    draw <- function() {
      x <- g$next_uint32()
      a <- (x %% .TWO16) * excl
      b <- (x %/% .TWO16) * excl
      t <- (b %% .TWO16) * .TWO16 + a
      c(t %% .TWO32, b %/% .TWO16 + t %/% .TWO32)
    }
    m <- draw()
    if (m[1] < excl) {
      thr <- (.TWO32 - 1 - rng) %% excl
      while (m[1] < thr) m <- draw()
    }
    m[2]
  }
  g$integers <- function(n, size = 1) {
    if (n - 1 >= .TWO32 - 1) stop("Ranges of 2^32 or more are not supported.", call. = FALSE)
    vapply(seq_len(size), function(i) if (n <= 1) 0 else g$lemire(n - 1), numeric(1))
  }
  # random_interval: masked rejection on the smallest covering bit mask.
  g$interval <- function(max) {
    if (max == 0) return(0)
    if (max > .TWO32 - 1) stop("Ranges of 2^32 or more are not supported.", call. = FALSE)
    m <- 2^ceiling(log2(max + 1))
    if (m <= max) m <- m * 2
    repeat {
      v <- g$next_uint32() %% m
      if (v <= max) return(v)
    }
  }
  # Fisher-Yates from the end down to index `first`; `bounded` selects the bounded-integer
  # draw of NumPy's _shuffle_int instead of the masked draw of _shuffle_raw.
  g$shuffle_tail <- function(x, first, bounded = FALSE) {
    n <- length(x)
    if (n > first) {
      for (i in (n - 1):first) {
        j <- if (bounded) g$lemire(i) else g$interval(i)
        tmp <- x[i + 1]
        x[i + 1] <- x[j + 1]
        x[j + 1] <- tmp
      }
    }
    x
  }
  g$permutation <- function(n) g$shuffle_tail(seq_len(n) - 1, 1)
  g$choice_p <- function(p) {
    cdf <- cumsum(p)
    cdf <- cdf / cdf[length(cdf)]
    findInterval(g$random(1), cdf)
  }
  g$choice_noreplace <- function(n, size) {
    if (size > n) stop("Cannot take a larger sample than the population.", call. = FALSE)
    if (n > 10000 && size > n %/% 50) {
      idx <- g$shuffle_tail(seq_len(n) - 1, max(n - size, 1), bounded = TRUE)
      return(idx[(n - size + 1):n])
    }
    out <- numeric(size)
    taken <- new.env(hash = TRUE, parent = emptyenv())
    for (j in (n - size):(n - 1)) {
      val <- if (j == 0) 0 else g$lemire(j)
      key <- format(val, scientific = FALSE)
      if (is.null(taken[[key]])) {
        assign(key, TRUE, envir = taken)
        out[j - n + size + 1] <- val
      } else {
        assign(format(j, scientific = FALSE), TRUE, envir = taken)
        out[j - n + size + 1] <- j
      }
    }
    if (size > 1) out <- g$shuffle_tail(out, 1, bounded = TRUE)
    out
  }
  g
}
