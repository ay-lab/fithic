##############################################################################
### To use the functions in this lib simply import this python module using
### import myStats
### Then you'll able able to call functions with the proper arguments using
### returnVal=myStats.func1(arg1,arg2)
##############################################################################
##############################################################################
import numpy as np

################### FUNC benjamini_hochberg_correction  #####################
#### Given an array of p-values (not necessarily sorted) and the number of total 
### tests that were performed to gather these p-values, this function performs
###  the multiple hypothesis testing correction described by Benjamini-Hochberg.
###
### 
### If the number of tests are much more compared to p-value array and
### the omitted p-values are all supposed to be zero you should use it like:
### q_array=benjamini_hochberg_correction([0.03,0.4,0.7,0.01],10)
### 
### If the number of tests are equal to the ones in p-values array then:
### p_array=[0.03,0.4,0.7,0.01]
### q_array=benjamini_hochberg_correction(p_array,len(p_array))
##############################################################################
def benjamini_hochberg_correction(p_values, num_total_tests):
	# assumes that p_values vector might not be sorted
	n = len(p_values)
	if n == 0:
		return []
	pvalsArray = np.asarray(p_values, dtype=np.float64)
	order = pvalsArray.argsort()
	sorted_pvals = pvalsArray[order]
	ranks = np.arange(1, n + 1, dtype=np.float64)
	bh = (sorted_pvals * num_total_tests) / ranks
	bh = np.minimum(bh, 1.0)
	bh[sorted_pvals == 1.0] = 1.0
	# Standard Benjamini-Hochberg monotonicity: step-up cumulative minimum
	# from largest to smallest p-value (q_(i) = min_{j >= i} min(1, m * p_(j) / j)).
	bh = np.minimum.accumulate(bh[::-1])[::-1]
	q_values = np.empty(n, dtype=np.float64)
	q_values[order] = bh
	return q_values.tolist()

################### FUNC meanAndVariance  ##################################
#### Given an array this function calculates the mean and variance 
##############################################################################
def meanAndVariance(a):
	#calculates variance using E(x^2) - (Ex)^2
	sumxsquared=0
	sumx=0
	for x in a:
		sumxsquared += (x*x)
		sumx += x
	mean=sumx/float(len(a))
	squaremean=sumxsquared/float(len(a))
	variance=squaremean - (mean*mean)
	return (mean, variance)

