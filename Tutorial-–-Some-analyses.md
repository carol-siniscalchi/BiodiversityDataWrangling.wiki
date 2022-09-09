Now that our dataset is ready, let's run some analyses. The main goal of the original study where this data came from was to examine the environmental drivers of nodulation, i.e., if the appearance of nodulation was related to changes in environmental conditions. We will see some of the methods that can be used to investigate these questions.

## Violin plots

The first thing we will do is plot a simple violin plot to see if there are differences between the environmental conditions that nodulators inhabit. We will use basic `ggplot` functions with the values stored in the `combined.fixed` object, and save the results as pdf.

```
pdf(file="BIO1.vs.nodulation.pdf", width = 6, height = 6)
ggplot(combined.fixed, aes(x = nodulation, y = BIO1, fill = nodulation)) + 
  geom_violin(trim = FALSE) + ylim(min(0), (max(300)))
dev.off()

pdf(file="elevation.vs.nodulation.pdf", width = 6, height = 6)
ggplot(combined.fixed, aes(x = nodulation, y = elevation, fill = nodulation)) + 
  geom_violin(trim = FALSE) + ylim(min(combined.fixed$elevation), (max(combined.fixed$elevation)))
dev.off()
```

We can also see if there are differences in the distribution of diversification rates between nodulators and non-nodulators:
```
pdf(file="DR.vs.nodulation.pdf", width = 6, height = 6)
ggplot(combined.fixed, aes(x = nodulation, y = DR, fill = nodulation)) + 
  geom_violin(trim = FALSE) + ylim(min(combined.fixed$DR), (max(combined.fixed$DR)))
dev.off()
```

One way to test if a variable is related to a trait is through linear regressions. Let's run a couple to test if our environmental variables are related to nodulation status

```
BIO1.l <- (lm(formula = BIO1 ~ nodulation, data = data.reduced))
summary(BIO1.l)
elevation.l <- (lm(formula = elevation ~ nodulation, data = data.reduced))
summary(elevation)
```

The summary should look like this:
```
Residuals:
    Min      1Q  Median      3Q     Max 
-204.79  -31.36    5.07   33.03   70.44 

Coefficients:
              Estimate Std. Error t value Pr(>|t|)    
(Intercept)    233.588      7.692  30.368  < 2e-16 ***
nodulationYes  -28.797      7.773  -3.705 0.000221 ***
```
This means that this variable is significantly related to the presence of nodulaiton.

One issue with linear regressions is that it does not take into account the fact that species may share similar niche spaces due to phylogenetic relationships. The possibility of phylogenetic replication breaks some fundamental assumptions of linear regressions, such as the need for independent observations. One method we can use that take this issue into account is called phylogenetic least squares (PGLS).  Let's rerun the two variables above:

The first thing we need to do is calculate a covariance matrix of the characters in relation to their phylogenetic relationships, using functions from the package `caper`. This can take a minute depending on the size of the dataset, so remember to save the object for future use: 
```
data_object <- comparative.data(tree.reduced, data.reduced, species, vcv=TRUE)
save(data_object, file = "combined_pgls_object.Rdata")
```
We use a similar formula to run the pgls function:
```
BIO1.p <- pgls(formula = as.numeric(BIO1) ~ nodulation, data = data_object)
summary(BIO1.p)
```

Let's look at the summary:
```
Residuals:
    Min      1Q  Median      3Q     Max 
-36.642  -5.440   0.109   5.606  32.912 

Branch length transformations:

kappa  [Fix]  : 1.000
lambda [Fix]  : 1.000
delta  [Fix]  : 1.000

Coefficients:
              Estimate Std. Error t value  Pr(>|t|)    
(Intercept)   232.3481    28.1276  8.2605 4.441e-16 ***
nodulationYes  -8.5097    18.3850 -0.4629    0.6435 
```
You'll notice that the result is not significant anymore. This is a good indication this trait is conserved in this tree, meaning that nodulation probably was not related to the occupation of this type of environment. 

Another set of questions we can ask is if these environmental variables are related to diversification of the group, so we can rerun the test using diversification rates instead of nodulation status. First the linear model:
```
BIO1.l.dr <- (lm(formula = BIO1 ~ DR, data = combined.fixed))
summary(BIO1.l.dr)
```
And then the PGLS. We don't need to recalculate the covariance matrix because DR is already included on it. 
```
BIO1.p.dr <- pgls(formula = as.numeric(BIO1) ~ as.numeric(DR), data = data_object)
summary(BIO1.p.dr)
```