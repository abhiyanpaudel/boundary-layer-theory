import matplotlib.pyplot as plt
import numpy as np

from .blasius import blasius, flat_plate


def main():
    U = 5.
    nu = 1.47e-5
    L = 0.1
    sol = blasius()
    x = np.linspace(0.001, L, 200)
    p = flat_plate(x, U, nu, sol=sol)
    print("f''(0) = %.9f" % sol.h[0])
    print("Cd = %.7f" % p.cd[-1])

    fig, ax = plt.subplots(1, 2, figsize=(9, 4))
    for xi in [L/4, L/2, L]:
        y = sol.eta*np.sqrt(nu*xi/U)
        ax[0].plot(sol.g, y*1000, label="x = %g mm" % (xi*1000))
    ax[0].set(xlabel="u/U", ylabel="y (mm)", ylim=(0, 4))
    ax[0].legend()
    ax[1].plot(x*1000, p.delta99*1000, label=r"$\delta_{99}$")
    ax[1].plot(x*1000, p.delta_star*1000, label=r"$\delta^*$")
    ax[1].plot(x*1000, p.theta*1000, label=r"$\theta$")
    ax[1].plot(x*1000, p.delta3*1000, label=r"$\delta_3$")
    ax[1].set(xlabel="x (mm)", ylabel="Thickness (mm)")
    ax[1].legend()
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
