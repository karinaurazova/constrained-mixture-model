# Constrained Mixture Model (CMM) & Constrained Mixture Model with Mechanical Feedback for stress analysis in various soft tissue deformation protocols

In this repository you will find Python scripts for implementing constrained mixture model for soft tissue with different deformation protocols. The scripts are based on mathematical model of constrained mixture model and constrained mixture model with mechanical feedback.

## Installation

To run the scripts, you will need to have Python installed on your machine. Use Python 3.10 or later. You can download Python from the official website: [https://www.python.org/](https://www.python.org/)

You will also need to install the following Python libraries:

```
python -m pip install numpy matplotlib jupyter
```

## Usage

1. Copy the repository to your local machine:

```
git clone https://github.com/karinaurazova/constrained-mixture-model.git
```

2. From the repository directory, run `jupyter notebook` and open the notebook for the desired model:

- `CMM_strech_constant.ipynb`: Implementation of the constrained mixture model with constant strech.
- `CMM_strech_cicle.ipynb`: Implementation of the constrained mixture model with cicle strech.
- `CMM_strech_increases_linearly.ipynb`: Implementation of the constrained mixture model with strech increases linearly.
- `CMM_with_mechanical_feedback.ipynb`: Implementation of the constrained mixture model with mechanical feedback, the following functions are written in this script constant strech, cicle strech, strech increases linearly.

3. Follow the instructions provided in the notebook and run all its cells. The notebooks import the shared solver from [`cmm.py`](cmm.py). Run `python -m unittest -v` from the repository directory to check the solver.

## Theory
These mathematical models are used to analyze the stress state of tendons and ligaments, but you can upgrade them for any soft tissue, not just unidirectional collagen fibers.
Writing the model scripts, I relied on the scientific works of Larry Taber  "Continuum Modeling in Mechanobiology" https://link.springer.com/book/10.1007/978-3-030-43209-6

The plots below are from the original version. Run the notebooks to generate curves from the corrected equations.

Here $J^n=dV^n/dV_0$ is the partial volume per unit initial mixture volume, $J=J^c+J^e+J^g$, and $\phi^g=J^g/J$. For $n=c,e$,
```math
\begin{aligned}
q^n(t,\tau)&=\exp[-k^{n-}(t-\tau)],\\
G_x^n(t)&=\left[J^n(t)/J^n(0)\right]^{1/(1+2\gamma)},\\
J^n(t)&=J^n(0)q^n(t,0)+\int_0^t j^{n+}(\tau)q^n(t,\tau)\,d\tau.
\end{aligned}
```
For the three notebooks with constant synthesis, $j^{n+}=k^{n+}J^n(0)$ and $J^g$ is constant. When $k^{n-}=0$, $J^n(t)=J^n(0)(1+k^{n+}t)$. The axial stress of the matrix uses free lateral faces, and the prescribed stretch is its elastic axial stretch. The initial fiber stretch is specified just after the initial load in the examples. If the prestretch is specified before the load, pass $\lambda_x(0^+)/\lambda_x(0^-)$ as `initial_stretch_ratio` for the initial cohort.

### Strech constant
In script `CMM_strech_constant.ipynb` the following system of equations is implemented:
```math
\begin{align}
    \begin{cases}
        &\boldsymbol{\sigma} = \boldsymbol{\sigma}_x^c + \boldsymbol{\sigma}_x^e + \boldsymbol{\sigma}_x^g,\\
        &\displaystyle \boldsymbol{\sigma}_x^c(t) =  \frac{J^c(0)}{J(t)}\bar{\boldsymbol{\sigma}_x^c}(\lambda_x^{c*}(t, 0))q^c(t, 0) + \frac{j^{c+}}{J(t)} \int\limits_0^t \bar{\boldsymbol{\sigma}_x^c}(\lambda_x^{c*}(t, \tau))q^c(t, \tau) d\tau,\\
       &\displaystyle \boldsymbol{\sigma}_x^e(t) = \frac{J^e(0)}{J(t)}\bar{\boldsymbol{\sigma}_x^e}(\lambda_x^{e*}(t, 0))q^e(t, 0) + \frac{j^{e+}}{J(t)} \int\limits_0^t \bar{\boldsymbol{\sigma}_x^e}(\lambda_x^{e*}(t, \tau))q^e(t, \tau) d\tau,\\
       &\displaystyle \boldsymbol{\sigma}_x^g(t) = 2\phi^g c_g\left(\hat{\lambda}^2 - \frac{1}{\hat{\lambda}}\right),\\
       &\displaystyle \bar{\boldsymbol{\sigma}}_x^c = 4c_c(\lambda_x^{c*})^2[(\lambda_x^{c*})^2 - 1]e^{\alpha_c [(\lambda_x^{c*})^2 - 1]^2},\\
       &\displaystyle \bar{\boldsymbol{\sigma}}_x^e = 4c_e(\lambda_x^{e*})^2[(\lambda_x^{e*})^2 - 1],\\
       %&\bar{\sigma}_x^g = 2c_g\lambda_i^2, \text{$i = x, y, z$}
       &\lambda_x^{c*}(t, \tau) = \lambda_{0}^c \frac{G_x^c(\tau)}{G_x^c(t)},\\
       &\lambda_x^{e*}(t, \tau) = \lambda_{0}^e \frac{G_x^e(\tau)}{G_x^e(t)}.
    \end{cases}
\end{align}
```
As a result of executing the script, "stress-time" graphs are displayed, however, you can upgrade the script and output any dependencies for the specified functions.

![strech_const](https://drive.google.com/uc?id=1aHdDiN7VW6J3sWlN_qVVtX7whx-ceLpB)

For example, you can display a graph of the change in partial volume over time

![change_mass](https://drive.google.com/uc?id=1aUyRcap6wdv5etUiHnT83zwLbNTLVqBE)

### Strech cicle
In script `CMM_strech_cicle.ipynb` the following system of equations is implemented:
```math
\begin{equation}
    \begin{cases}
        &\displaystyle \boldsymbol{\sigma} = \boldsymbol{\sigma}_x^c + \boldsymbol{\sigma}_x^e + \boldsymbol{\sigma}_x^g,\\
        &\displaystyle \boldsymbol{\sigma}_x^c(t) = \frac{J^c(0)}{J(t)}\bar{\boldsymbol{\sigma}_x^c}(\lambda_x^{c*}(t, 0))q^c(t, 0) + \frac{j^{c+}}{J(t)} \int\limits_0^t \bar{\boldsymbol{\sigma}_x^c}(\lambda_x^{c*}(t, \tau))q^c(t, \tau) d\tau,\\
       &\displaystyle \boldsymbol{\sigma}_x^e(t) = \frac{J^e(0)}{J(t)}\bar{\boldsymbol{\sigma}_x^e}(\lambda_x^{e*}(t, 0))q^e(t, 0) + \frac{j^{e+}}{J(t)} \int\limits_0^t \bar{\sigma_x^e}(\lambda_x^{e*}(t, \tau))q^e(t, \tau) d\tau,\\
       &\displaystyle \boldsymbol{\sigma}_x^g(t) = 2\phi^g c_g\left([\hat{\lambda}(1 + a\sin^2(\pi t/T))]^2 - \frac{1}{\hat{\lambda}(1 + a\sin^2(\pi t/T))}\right),\\
       &\displaystyle \bar{\boldsymbol{\sigma}}_x^c = 4c_c(\lambda_x^{c*})^2[(\lambda_x^{c*})^2 - 1]e^{\alpha_c [(\lambda_x^{c*})^2 - 1]^2},\\
       &\displaystyle \bar{\boldsymbol{\sigma}}_x^e = 4c_e(\lambda_x^{e*})^2[(\lambda_x^{e*})^2 - 1],\\
       &\displaystyle \lambda_x^{c*}(t, \tau) = \lambda_{0}^c \frac{(1 + a\sin^2(\pi t/T))}{(1 + a\sin^2(\pi \tau/T))}\frac{G_x^c(\tau)}{G_x^c(t)},\\
       &\displaystyle \lambda_x^{e*}(t, \tau) = \lambda_{0}^e \frac{(1 + a\sin^2(\pi t/T))}{(1 + a\sin^2(\pi \tau/T))}\frac{G_x^e(\tau)}{G_x^e(t)} \\
    \end{cases}
\end{equation}
```
As a result of executing the script, "stress-time" graphs are displayed, however, you can upgrade the script and output any dependencies for the specified functions.

Here $T$ is the cycle period and $a$ is the dimensionless amplitude.

![strech_cicle](https://drive.google.com/uc?id=16xCtKoHl38UuSnyKi7uUokulHPV95v9-)
### Strech increases linearly
In script `CMM_strech_increases_linearly.ipynb` the following system of equations is implemented:
```math
\begin{equation}
    \begin{cases}
        &\boldsymbol{\sigma} = \boldsymbol{\sigma}_x^c + \boldsymbol{\sigma}_x^e + \boldsymbol{\sigma}_x^g,\\
        &\displaystyle \boldsymbol{\sigma}_x^c(t) = \frac{J^c(0)}{J(t)}\bar{\boldsymbol{\sigma}_x^c}(\lambda_x^{c*}(t, 0))q^c(t, 0) + \frac{j^{c+}}{J(t)} \int\limits_0^t \bar{\boldsymbol{\sigma}_x^c}(\lambda_x^{c*}(t, \tau))q^c(t, \tau) d\tau,\\
       &\displaystyle \boldsymbol{\sigma}_x^e(t) = \frac{J^e(0)}{J(t)}\bar{\boldsymbol{\sigma}_x^e}(\lambda_x^{e*}(t, 0))q^e(t, 0) + \frac{j^{e+}}{J(t)} \int\limits_0^t \bar{\boldsymbol{\sigma}_x^e}(\lambda_x^{e*}(t, \tau))q^e(t, \tau) d\tau,\\
       &\displaystyle \boldsymbol{\sigma}_x^g(t) = 2\phi^g c_g\left((\hat{\lambda}(1 + at))^2 - \frac{1}{\hat{\lambda}(1 + at)}\right),\\
       &\displaystyle \bar{\boldsymbol{\sigma}}_x^c = 4c_c(\lambda_x^{c*})^2[(\lambda_x^{c*})^2 - 1]e^{\alpha_c [(\lambda_x^{c*})^2 - 1]^2},\\
       &\displaystyle \bar{\boldsymbol{\sigma}}_x^e = 4c_e(\lambda_x^{e*})^2[(\lambda_x^{e*})^2 - 1],\\
       &\lambda_x^{c*}(t, \tau) = \lambda_{0}^c \frac{(1 + at)}{(1 + a\tau)}\frac{G_x^c(\tau)}{G_x^c(t)},\\
       &\lambda_x^{e*}(t, \tau) = \lambda_{0}^e \frac{(1 + at)}{(1 + a\tau)}\frac{G_x^e(\tau)}{G_x^e(t)}.
    \end{cases}
\end{equation}
```
As a result of executing the script, "stress-time" graphs are displayed, however, you can upgrade the script and output any dependencies for the specified functions.

![strech_increases_linearly](https://drive.google.com/uc?id=12Rnh0vtg1jCc0qRE4PQQ1GiGIHVwiSv_)
***
You can upgrade the squeaks and compare different deformation protocols on the same graph.
### CMM with mechanical feedback and the deformation protocols are the same as in CMM
Before that, I believed that the rate of production of new fibers depends only on time, but in life, the processes of growth and remodeling are controlled by the internal stress of the system.
According to a number of experimental data, collagen synthesis increases with increasing applied loads.
As a phenomenological law of remodeling, taking into account this fact, I will use the following ratio for the rate of fiber production:
```math
\begin{align}
    j^{n+}(t)=\frac{J^n(t)}{J^n(0)}  j_0^{n+}[1+K^{n+}\cdot(\hat{\boldsymbol{\sigma}}(t)-1)]
\end{align}
```
where
```math
\begin{align}
    \hat{\boldsymbol{\sigma}}(t) = \frac{\boldsymbol{\sigma}_x^n(t)}{\boldsymbol{\sigma}_0^n},
\end{align}
```
and $\sigma_0^n$ a kind of homeostatic tension for $n$ fiber families, $j_0^{n+}$ a positive constant.

Taking into account the new law for the rate of production of new fibers, I obtain the following system of Volterra integral equations of the second kind for fiber tension and partial volume of collagen:
```math
\begin{aligned}
\boldsymbol{\sigma}_x^c(t)
&=\frac{J^c(0)q^c(t,0)\bar{\boldsymbol{\sigma}}_x^c(\lambda_x^{c*}(t,0))
+\displaystyle\int_0^t j^{c+}(\tau)q^c(t,\tau)
   \bar{\boldsymbol{\sigma}}_x^c(\lambda_x^{c*}(t,\tau))\,d\tau}{J(t)},\\
J^c(t)&=J^c(0)q^c(t,0)+\int_0^t j^{c+}(\tau)q^c(t,\tau)\,d\tau,\\
j^{c+}(\tau)&=k^{c+}J^c(\tau)\left[1+K^{c+}\left(\frac{\boldsymbol{\sigma}_x^c(\tau)}{\sigma_0^c}-1\right)\right].
\end{aligned}
```
At the same time, I will assume that only collagen synthesis obeys the feedback law, the law of growth and remodeling for elastin remains unchanged.

I transform the system by replacing the integrals with sums over the deposition history. The calculation interpolates the integrand other than $q^n$ linearly between time nodes and integrates the survival factor over each interval:
```math
\begin{aligned}
\mathcal Q_i^n[B]
 &=\sum_{j=1}^{i} q^n(t_i,t_j)\,h_j\big[\ell(z_j^n)B(t_i,t_{j-1})+r(z_j^n)B(t_i,t_j)\big],\\
h_j&=t_j-t_{j-1},\qquad z_j^n=k^{n-}h_j,\\
\ell(z)&=\frac{1-(1+z)e^{-z}}{z^2},\qquad r(z)=\frac{1-e^{-z}}{z}-\ell(z).
\end{aligned}
```
At $z=0$, both weights are $1/2$ and the rule reduces to the trapezoid rule. For the volume integral, $B(t_i,\tau)=j^{n+}(\tau)$. For the stress integral, $B(t_i,\tau)=j^{n+}(\tau)\bar{\boldsymbol{\sigma}}_x^n(\lambda_x^{n*}(t_i,\tau))$.

As a homeostatic stress, I take
```math
\sigma_0^c=\boldsymbol{\sigma}_x^c(0)
=\frac{J^c(0)}{J(0)}\bar{\boldsymbol{\sigma}}_x^c(\lambda_x^{c*}(0,0)),
\qquad J(0)=1,\quad J^c(0)=\phi_0^c.
```
For positive gain this reference stress must be positive, and the production multiplier must be nonnegative. At each time step, simple iteration updates the current production rate $j^{c+}(t_i)$. At a given iterate $p_i^{(m)}$ the volume and stress are evaluated with the history through $t_i$, and earlier production rates are fixed. The iteration accepts the current step when $|p_i^{(m)}-p_i^{(m+1)}| \leq 10^{-12}+10^{-10}|p_i^{(m+1)}|$. An error is reported if the iteration limit is reached.

For a matched comparison with $K^{c+}=0$, the production remains proportional to the current collagen volume. The feedback notebook uses the same production law and time nodes in the comparison and displays the differences over the finite window selected by `comparison_end`.

As a result, by analogy with the CMM, I obtain such systems of equations:
#### Strech constant
```math
\begin{equation}
\begin{cases}
&\boldsymbol{\sigma}(t_i)=\boldsymbol{\sigma}_x^c(t_i)+\boldsymbol{\sigma}_x^e(t_i)+\boldsymbol{\sigma}_x^g(t_i),\\
&\displaystyle J^c(t_i)=J^c(0)q^c(t_i,0)+\mathcal Q_i^c[j^{c+}],\\
&\displaystyle \boldsymbol{\sigma}_x^n(t_i)=
\frac{J^n(0)q^n(t_i,0)\bar{\boldsymbol{\sigma}}_x^n(\lambda_x^{n*}(t_i,0))
+\mathcal Q_i^n[j^{n+}\bar{\boldsymbol{\sigma}}_x^n]}{J(t_i)},\quad n=c,e,\\
&\displaystyle \boldsymbol{\sigma}_x^g(t_i) = 2\phi^g c_g\left(\hat{\lambda}^2 - \frac{1}{\hat{\lambda}}\right),\\
&\displaystyle \bar{\boldsymbol{\sigma}}_x^c = 4c_c(\lambda_x^{c*})^2[(\lambda_x^{c*})^2 - 1]e^{\alpha_c [(\lambda_x^{c*})^2 - 1]^2},\\
&\displaystyle \bar{\boldsymbol{\sigma}}_x^e = 4c_e(\lambda_x^{e*})^2[(\lambda_x^{e*})^2 - 1],\\
&\lambda_x^{c*}(t, \tau) = \lambda_{0}^c \frac{G_x^c(\tau)}{G_x^c(t)},\\
&\lambda_x^{e*}(t, \tau) = \lambda_{0}^e \frac{G_x^e(\tau)}{G_x^e(t)}.
\end{cases}
\end{equation}
```

#### Strech cicle
```math
\begin{equation}
\begin{cases}
&\boldsymbol{\sigma}(t_i)=\boldsymbol{\sigma}_x^c(t_i)+\boldsymbol{\sigma}_x^e(t_i)+\boldsymbol{\sigma}_x^g(t_i),\\
&\displaystyle J^c(t_i)=J^c(0)q^c(t_i,0)+\mathcal Q_i^c[j^{c+}],\\
&\displaystyle \boldsymbol{\sigma}_x^n(t_i)=
\frac{J^n(0)q^n(t_i,0)\bar{\boldsymbol{\sigma}}_x^n(\lambda_x^{n*}(t_i,0))
+\mathcal Q_i^n[j^{n+}\bar{\boldsymbol{\sigma}}_x^n]}{J(t_i)},\quad n=c,e,\\
&\displaystyle \boldsymbol{\sigma}_x^g(t_i) = 2\phi^g c_g\left([\hat{\lambda}(1 + a\sin^2(\pi t_i/T))]^2 - \frac{1}{\hat{\lambda}(1 + a\sin^2(\pi t_i/T))}\right),\\
&\displaystyle \bar{\boldsymbol{\sigma}}_x^c = 4c_c(\lambda_x^{c*})^2[(\lambda_x^{c*})^2 - 1]e^{\alpha_c [(\lambda_x^{c*})^2 - 1]^2},\\
&\displaystyle \bar{\boldsymbol{\sigma}}_x^e = 4c_e(\lambda_x^{e*})^2[(\lambda_x^{e*})^2 - 1],\\
&\displaystyle \lambda_x^{c*}(t, \tau) = \lambda_{0}^c \frac{(1 + a\sin^2(\pi t/T))}{(1 + a\sin^2(\pi \tau/T))}\frac{G_x^c(\tau)}{G_x^c(t)},\\
&\displaystyle \lambda_x^{e*}(t, \tau) = \lambda_{0}^e \frac{(1 + a\sin^2(\pi t/T))}{(1 + a\sin^2(\pi \tau/T))}\frac{G_x^e(\tau)}{G_x^e(t)} \\
\end{cases}
\end{equation}
```

#### Strech increases linearly
```math
\begin{equation}
\begin{cases}
&\boldsymbol{\sigma}(t_i)=\boldsymbol{\sigma}_x^c(t_i)+\boldsymbol{\sigma}_x^e(t_i)+\boldsymbol{\sigma}_x^g(t_i),\\
&\displaystyle J^c(t_i)=J^c(0)q^c(t_i,0)+\mathcal Q_i^c[j^{c+}],\\
&\displaystyle \boldsymbol{\sigma}_x^n(t_i)=
\frac{J^n(0)q^n(t_i,0)\bar{\boldsymbol{\sigma}}_x^n(\lambda_x^{n*}(t_i,0))
+\mathcal Q_i^n[j^{n+}\bar{\boldsymbol{\sigma}}_x^n]}{J(t_i)},\quad n=c,e,\\
&\displaystyle \boldsymbol{\sigma}_x^g(t_i) = 2\phi^g c_g\left((\hat{\lambda}(1 + at))^2 - \frac{1}{\hat{\lambda}(1 + at)}\right),\\
&\displaystyle \bar{\boldsymbol{\sigma}}_x^c = 4c_c(\lambda_x^{c*})^2[(\lambda_x^{c*})^2 - 1]e^{\alpha_c [(\lambda_x^{c*})^2 - 1]^2},\\
&\displaystyle \bar{\boldsymbol{\sigma}}_x^e = 4c_e(\lambda_x^{e*})^2[(\lambda_x^{e*})^2 - 1],\\
&\lambda_x^{c*}(t, \tau) = \lambda_{0}^c \frac{(1 + at)}{(1 + a\tau)}\frac{G_x^c(\tau)}{G_x^c(t)},\\
&\lambda_x^{e*}(t, \tau) = \lambda_{0}^e \frac{(1 + at)}{(1 + a\tau)}\frac{G_x^e(\tau)}{G_x^e(t)}.
\end{cases}
\end{equation}
```
***
In this script, all the deformation protocols I am interested in are implemented at once and graphs of all three are displayed at once, however, you can upgrade the script and output only the information that interests you.

![mechanical_feedback](https://drive.google.com/uc?id=1-aHKGuP-ZxZlbG7DfAkOXBufJYmEWZV2)

## Contributing

If you have any suggestions or improvements for the scripts, feel free to open a pull request (or you can email me: karina_urazova@icloud.com) or create an issue on the repository.

***
**Thank you for your interest in the Constrained Mixture Model with/without mechanical feedback project. I hope this framework proves valuable for your research and applications.**
