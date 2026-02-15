#region imports
import Gauss_Elim as GE
from math import sqrt, pi, exp, cos
#endregion

#region function definitions
def Probability(PDF, args, c, GT=True):
    """
    This is the function to calculate the probability that x is >c or <c depending
    on the GT boolean.
    Step 1:  unpack args into mu and stDev
    Step 2:  compute lhl and rhl for Simpson
    Step 3:  package new tuple args1=(mu, stDev, lhl, rhl) to be passed to Simpson
    Step 4:  call Simpson with GNPDF and args1
    Step 5:  return probability
    :param PDF: the probability density function to be integrated
    :param args: a tuple with (mean, standard deviation)
    :param c: value for which we ask the probability question
    :param GT: boolean deciding if we want probability x>c (True) or x<c (False)
    :return: probability value
    """
    #Complete step 1 and unpack the args
    mu, sig = args
    #Step 2, computing lhl and rhl
    lhl = mu - 5 * sig
    rhl = c

    #Step 3, calling the Simpson numerical intergration
    p = Simpson(PDF, (mu, sig, lhl, rhl)) #<-- The previous had a 0 that gave me trouble, so I changed it to this
    #Step 4, returning the probability. If GT is true than 1-area (left) returns
    if GT: # If P(X>c) subtract the left side out of the area
        return 1-p
    else:
        return p #Just returns area to the left if not

def GPDF(args):
    """
    Here is where I will define the Gaussian probability density function.
    This requires knowing the population mean and standard deviation.
    To compute the GPDF at any value of x, I just need to compute as stated
    in the homework assignment.
    Step 1:  unpack the args tuple into variables called: x, mu, stDev
    Step 2:  compute GPDF value at x
    Step 3:  return value
    :param args: (x, mean, standard deviation)  tuple in that order
    :return: value of GPDF at the desired x
    """
    # Step 1: unpack args
    x, mu, sig = args
    # step 2: compute GaussPDF (GPDF) value
    fx = (1 / (sig * sqrt(2 * pi))) * exp(-0.5 * ((x - mu) / sig) ** 2)
    # step 3: return value
    return fx

def Simpson(fn, args, N=100):
    """
    This executes the Simpson 1/3 rule for numerical integration (see page 832, Table 19.4).
    As I recall:
    1. divide the range from x=lhl to x=rhl into an even number of parts. Perhaps 20?
    2. compute fx at each x value between lhl and rhl
    3. sum the even and odd values of fx as prescribed
    4. return the area beneath the function fx
    :param fx: some function of x to integrate
    :param args: a tuple containing (mean, stDev, lhl, rhl)
    :return: the area beneath the function between lhl and rhl
    """
    #Unpack args
    mu, sig, lhl, rhl = args
    #1/3 rule, & making N even by adding 1 to it if it is odd
    if N % 2 !=0:
        N+=1
    #Finding width of each slice, with the /N giving the per slice part of the width
    h = (rhl-lhl)/ N
    #Evaluating at start and end points
    area = fn((lhl, mu, sig)) + fn((rhl, mu, sig))
    #Loop going through intermediate points
    for i in range(1, N):     #Had Gemini AI assist me in writing the loop
        x_i = lhl + i*h
        #Multiplying by 2 if the index is even
        if i % 2 == 0:
            area +=2*fn((x_i, mu, sig))
        else:
            area += 4*fn((x_i, mu, sig))
            #^^ The above code multiplies by 4 if the index is odd
    area *= (h/3)
    return area

def Secant(fcn, x0, x1, maxiter=10, xtol=1e-5):
    """
    This funciton implements th Secant method to find the root of an equation.  You should write your equation in a form
    fcn = 0 such that when the correct value of x is selected, the fcn actually equals zero (or very close to it).
    :param fcn: the function for which we want to find the root
    :param x0: x value in neighborhood of root (or guess 1)
    :param x1: another x value in neighborhood of root (or guess x0+1)
    :param maxiter: exit if the number of iterations (new x values) equals this number
    :param xtol:  exit if the |xnewest - xprevious| < xtol
    :return: tuple with: (the final estimate of the root (most recent value of x), number of iterations)
    """
    for i in range(maxiter):
        f_x1 = fcn(x1)
        f_x0 = fcn(x0) #Calculating the value for the function at both points

        if (f_x1 - f_x0) ==0:
            return x1, i
        x_new = x1- f_x1 * (x1 - x0) / (f_x1 - f_x0)
        if abs(x_new - x1) < xtol: #Checkign to see if it's within tolerance
            return x_new, i +1

        x0 = x1
        x1 = x_new #Updating points
    return x1, maxiter

def GaussSeidel(Aaug, x, Niter = 15):
    """
    This should implement the Gauss-Seidel method (see page 860, Tabl 20.2) for solving a system of equations.
    :param Aaug: The augmented matrix from Ax=b -> [A|b]
    :param x:  An initial guess for the x vector. if A is nxn, x is nx1
    :param Niter:  Number of iterations to run the GS method
    :return: the solution vector x
    """
    # Step 1:  make the augmented matrix diagonal dominant
    # Step 2:  in a loop:
    # Step 2a:  solve first row for x[0] using old values for x[1], etc
    # Step 2b:  solve remaining rows for x[i] using new values above and old values below
    # Step 3:  return x after Niter
    Aaug = GE.MakeDiagDom(Aaug)
    n_Rows = len(Aaug)
    n_Cols = len(Aaug[0])

    for k in range(Niter): #switched j to k for outside loop
        for i in range(n_Rows):
            rhs = Aaug[i][n_Cols-1]
            for j in range(n_Rows):
                if i != j:
                    rhs -= Aaug[i][j]*x[j]
            x[i]=rhs/Aaug[i][i] # we can run into a problem if the diagonal has a zero
    return x

def main():
    '''
    This is a function I created for testing the numerical methods locally.
    :return: None
    '''
    #region testing GPDF
    fx = GPDF((0,0,1))
    print("{:0.5f}".format(fx))  # Does this match the expected value?
    #edregion

    #region testing Simpson
    p=Simpson(GPDF,(0,1,-5,0)) # should return 0.5
    print("p={:0.5f}".format(p))  # Does this match the expected value?
    #endregion

    #region testing Probability
    p1 = Probability(GPDF, (0,1),0,True)
    print("p1={:0.5f}".format(p1))  # Does this match the expected value?
    #endregion
    pass

#endregion

#region function calls
if __name__ == '__main__':
    main()
#endregion