import ROOT
import numpy as np

def Get_X_min_max(h):

    N_bins = h.GetXaxis().GetNbins()
    integral = h.Integral(1,N_bins+1)

    X_min = 0.0
    X_max = 0.0

    for i in range(N_bins):

        a = h.Integral(1,i)/integral

        if(a>0.005 and a<0.05):

            X_min = h.GetBinCenter(i)
            break

    for i in range(N_bins):

        a = h.Integral(1,i)/integral

        if(a>0.96 and a<0.97):

            X_max = h.GetBinCenter(i)
            break

    return X_min, X_max

def USP(x, p):

    X_prime = x[0] - p[1]
    a = 1 + X_prime*p[3]/p[2]
    pow_a = p[3]**(-2)

    if a<0 or X_prime*p[3]/p[2]<-1 or pow_a>1e6:

        return 0.0

    b = a**pow_a

    if(-X_prime/(p[2]*p[3])>100):

        return 0.0

    c = np.exp(-X_prime/(p[2]*p[3]))

    return p[0]*b*c


def X_mu_max_fit(data, sim_name):
    
    print("Now fitting:", sim_name)

    hist = ROOT.TH1D(sim_name,sim_name,100,0,2000)
    for x in data:
        hist.Fill(x)

    X_min_fit = Get_X_min_max(hist)[0]
    X_max_fit = Get_X_min_max(hist)[1]

    print(X_min_fit)
    print(X_max_fit)

    probabilities = []
    X_min_array = []
    X_max_array = []

    for iMin in range(5):
        for iMax in range(10):

            USP_fit = ROOT.TF1(f"USP_fit_{sim_name}_{X_min_fit}_{X_max_fit}",USP,X_min_fit,X_max_fit,4)

            USP_fit.SetParameters(hist.GetMaximum(), hist.GetMean(), 260.0, 0.3)
            hist.Fit(USP_fit, "QRN", "")

            probabilities.append(USP_fit.GetProb())
            X_min_array.append(X_min_fit)
            X_max_array.append(X_max_fit)

            X_max_fit -= hist.GetBinWidth(1)

        X_min_fit += hist.GetBinWidth(1)

        if X_min_fit < 0.0: X_min_fit = 0.0

    best_probability = np.max(probabilities)
    best_index = np.argmax(probabilities)

    USP_final_fit = ROOT.TF1(f"USP_final_fit_{sim_name}_{X_min_array[best_index]}_{X_max_array[best_index]}",USP,X_min_array[best_index],X_max_array[best_index],4)

    USP_final_fit.SetParName(0, "N_{max}^{#mu}")
    USP_final_fit.SetParName(1,"X_{max}^{#mu}")
    USP_final_fit.SetParName(2,"L")
    USP_final_fit.SetParName(3,"R") 
    USP_final_fit.SetLineColor(2)
    USP_final_fit.SetLineWidth(2)

    USP_final_fit.SetParameters(hist.GetMaximum(), hist.GetMean(), 260.0, 0.3)
    hist.Fit(USP_fit, "QRN", "")

    X_mu_max = USP_final_fit.GetParameter(1)

    print("USP fit results:")
    print("N_max =", USP_final_fit.GetParameter(0))
    print("X_mu_max =", X_mu_max)
    print("L =", USP_final_fit.GetParameter(2))
    print("R =", USP_final_fit.GetParameter(3))
    
    print("\nChi2 =", USP_final_fit.GetChisquare(), ", Ndof =", USP_final_fit.GetNDF())
    #print("Reduced Chi2 =", USP_final_fit.GetChisquare()/USP_final_fit.GetNDF())
    print("Probability =", best_probability, "\n\n")

    output_objects = {"hist": hist, "function": USP_final_fit, "Xmumax": X_mu_max}

    return output_objects

