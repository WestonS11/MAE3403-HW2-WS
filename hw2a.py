#region imports
from math import sqrt, pi, exp
from NumericalMethods import GPDF, Simpson, Probability
#endregion

#region function definitions
def main():
    """
    I want to integrate the Gaussian probability density function between
    a left hand limit = (mean - 5*stDev) to a right hand limit = (c).  Here
    is my step-by-step plan:
    1. Decide mean, stDev, and c and if I want P(x>c) or P(x<c).
    2. Define args tuple and c to be passed to Probability
    3. Pass args, and a callback function (GPDF) to Probability
    4. In probability, pass along GPDF to Simpson along with the appropriate args tuple
    5. Return the required probability from Probability and print to screen.
    :return: Nothing to return, just print results to screen.
    """
    #region testing user input
    # The following code solicites user input through the CLI.

    #FIRST CASE
    mean1 = 100
    stDev1 = 12.5
    c1 = 105
    #GT is going to be false because for this case we want x<c.
    res1 = Probability(GPDF, (mean1, stDev1), c1, GT=False) #Got this code from Gemini AI. It helped me descipher what to do to get desired output from the user inputs previously in code
    print(f"P(x<{c1:.2f}|N({mean1},{stDev1}))={res1:.2f}")

    #GT = True if input("Probability greater than c?").lower() in ["y","yes","true"] else False---- Didn't use this becasue it wasn't specific to 2 cases
    #SECOND CASE
    mean2 = 100
    stDev2=3
    c2= mean2 + 2*stDev2
    #GT is going to be true because we want x>c.
    res2 = Probability(GPDF, (mean2, stDev2), c2, GT=True) #Got this code from Gemini AI. It helped me descipher what to do to get desired output from the user inputs previously in code
    print(f"P(x>{c2:.2f}|N({mean2},{stDev2}))={res2:.2f}")
    #result = Probability(GPDF, (mean, stDev), c, GT)

    #print("P(x"+(">" if GT else "<") + c +"|"+mean+", "+stDev +")")  took this out and replaced with 2 specific scenarios, as the answer was asking for
    #endregion
#endregion

if __name__ == "__main__":
    main()