import csv
import math
import os

import matplotlib.pyplot as plt
import numpy as np

os.chdir(os.path.dirname(os.path.abspath(__file__)))
BASE_DIR=os.path.dirname(os.path.abspath(__file__))
PROJECT_DIR=os.path.dirname(os.path.dirname(BASE_DIR))
# runs directory has all the outputs of the python FFT model, including the output file used for comparison with the RTL and the frequency-domain plot.
runs_dir=os.path.join(PROJECT_DIR, "runs", "python")
os.makedirs(runs_dir, exist_ok=True)

###############################################################################
# Fixed-point format helpers
###############################################################################


def fxp_specs(int_bits, frac_bits, total_bits=16):
    assert int_bits+frac_bits==total_bits
    return {
        "int_bits":int_bits,
        "frac_bits": frac_bits,
        "total_bits":total_bits,
        "min_code": -(2**(total_bits - 1)),
        "max_code":(2**(total_bits - 1) - 1),
        "scale":2**frac_bits,
    }


def float_to_fxp(val, fmt):
    scale=fmt["scale"]
    lo=fmt["min_code"]
    hi=fmt["max_code"]

    # Floors toward -inf so the truncation direction matches the RTL, whose
    # datapath drops fractional bits with an arithmetic right shift (>>>).
    def q_scalar(z):
        if np.iscomplexobj(z):
            r=np.floor(z.real*scale).astype(np.int64)
            i=np.floor(z.imag* scale).astype(np.int64)
            r= np.clip(r, lo, hi).astype(np.int32)
            i=np.clip(i, lo, hi).astype(np.int32)
            return r+1j*i

        zz=np.floor(z*scale).astype(np.int64)
        zz= np.clip(zz, lo, hi).astype(np.int32)
        return zz

    if isinstance(val, np.ndarray):
        out_dtype=complex if np.iscomplexobj(val) else np.int32
        out= np.zeros(val.shape, dtype=out_dtype)
        it=np.nditer(
            val,
            flags=["multi_index", "refs_ok"],
            op_flags=["readonly"],
        )
        while not it.finished:
            out[it.multi_index]=q_scalar(it[0].item())
            it.iternext()
        return out

    return q_scalar(val)


def fxp_to_float(val,fmt):
    scale=fmt["scale"]
    if np.iscomplexobj(val):
        return (val.real / scale) + 1j * (val.imag / scale)
    return val/scale


def fxp_add(a, b, fmt):
    lo=fmt["min_code"]
    hi=fmt["max_code"]

    if np.iscomplexobj(a) or np.iscomplexobj(b):
        ar=a.real if np.iscomplexobj(a) else a
        ai=a.imag if np.iscomplexobj(a) else  0
        br=b.real if np.iscomplexobj(b) else b
        bi=b.imag if np.iscomplexobj(b) else 0

        rr=ar.astype(np.int64)+br.astype(np.int64)
        ii=ai.astype(np.int64)+bi.astype(np.int64)
        rr=np.clip(rr, lo, hi).astype(np.int32)
        ii=np.clip(ii, lo, hi).astype(np.int32)
        return rr+1j*ii

    c=a.astype(np.int64)+b.astype(np.int64)
    c=np.clip(c,lo,hi).astype(np.int32)
    return c


def fxp_sub(a,b,fmt):
    lo=fmt["min_code"]
    hi=fmt["max_code"]

    if np.iscomplexobj(a) or np.iscomplexobj(b):
        ar=a.real if np.iscomplexobj(a) else a
        ai=a.imag if np.iscomplexobj(a) else 0
        br=b.real if np.iscomplexobj(b) else b
        bi=b.imag if np.iscomplexobj(b) else 0

        rr=ar.astype(np.int64) - br.astype(np.int64)
        ii=ai.astype(np.int64) - bi.astype(np.int64)
        rr=np.clip(rr, lo, hi).astype(np.int32)
        ii=np.clip(ii, lo, hi).astype(np.int32)
        return rr+1j*ii

    c=a.astype(np.int64)-b.astype(np.int64)
    c=np.clip(c,lo,hi).astype(np.int32)
    return c


def fxp_mul(a,b,fmt_a,fmt_b,fmt_out):
    fa=fmt_a["frac_bits"]
    fb=fmt_b["frac_bits"]
    fo=fmt_out["frac_bits"]
    shift=fa+fb-fo

    lo=fmt_out["min_code"]
    hi= fmt_out["max_code"]

    def trunc_shift(v):
        if shift>0:
            return v>>shift
        if shift<0:
            return v<<(-shift)
        return v

    if np.iscomplexobj(a) or np.iscomplexobj(b):
        ar=a.real if np.iscomplexobj(a) else a
        ai=a.imag if np.iscomplexobj(a) else 0
        br=b.real if np.iscomplexobj(b) else b
        bi=b.imag if np.iscomplexobj(b) else 0

        pr=ar.astype(np.int64)*br.astype(np.int64)-ai.astype(
            np.int64
        )*bi.astype(np.int64)
        pi=ar.astype(np.int64)*bi.astype(np.int64)+ai.astype(
            np.int64
        )*br.astype(np.int64)

        pr_s=trunc_shift(pr)
        pi_s=trunc_shift(pi)

        pr_s=np.clip(pr_s,lo,hi).astype(np.int32)
        pi_s=np.clip(pi_s,lo,hi).astype(np.int32)
        return pr_s+1j*pi_s

    prod=a.astype(np.int64)*b.astype(np.int64)
    prod_s=trunc_shift(prod)
    prod_s=np.clip(prod_s,lo,hi).astype(np.int32)
    return prod_s


def twiddle_quantized(k,block,fmt_tw):
    angle=-2j*np.pi*k/block
    W= np.exp(angle)
    return float_to_fxp(W,fmt_tw),fmt_tw


###############################################################################
# CSV writer helper
###############################################################################


def write_stage_csv(filename,X):
    with open(filename,"w",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["real","imag"])
        for x in X:
            writer.writerow([int(np.real(x)), int(np.imag(x))])


def write_inp_csv(filename, X):
    with open(filename, "w", newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["sample"])
        for x in X:
            writer.writerow([x])


###############################################################################
# Fixed-point DIF FFT core
###############################################################################


def dif_fft_radix2_fixedpoint(x_adc, base_filename="stage"):
    N=x_adc.shape[0]
    assert N==8
    nstages=int(math.log2(N))
    assert nstages==3

    stage_formats=[
        fxp_specs(2,14,16),
        fxp_specs(3,13,16),
        fxp_specs(4,12,16),
    ]

    fmt_stage0=fxp_specs(1,11,12)
    X=float_to_fxp(x_adc.astype(np.complex128),fmt_stage0)

    X_float=fxp_to_float(X,fmt_stage0)
    X=float_to_fxp(X_float,stage_formats[0])

    fmt_tw=fxp_specs(1,15,16)
    fmt0,fmt1,fmt2=stage_formats

    def _cv(z,fmt_a,fmt_b):
        return float_to_fxp(fxp_to_float(z,fmt_a),fmt_b)

    u=[fxp_add(X[i], X[i+4], fmt0) for i in range(4)]
    d=[fxp_sub(X[i], X[i+4], fmt0) for i in range(4)]

    W1,_=twiddle_quantized(1,N,fmt_tw)
    W2,_=twiddle_quantized(2,N,fmt_tw)
    W3,_=twiddle_quantized(3,N,fmt_tw)
    v0=d[0]
    v1=fxp_mul(d[1],W1,fmt0,fmt_tw,fmt0)
    v2=fxp_mul(d[2],W2,fmt0,fmt_tw,fmt0)
    v3 =fxp_mul(d[3],W3,fmt0,fmt_tw,fmt0)

    u=[_cv(t,fmt0,fmt1) for t in u]
    v0,v1,v2,v3=(_cv(t,fmt0,fmt1) for t in (v0,v1,v2,v3))

    W4_1, _=twiddle_quantized(1,4,fmt_tw)
    p0=fxp_add(u[0],u[2],fmt1)
    p1=fxp_add(u[1],u[3],fmt1)
    q0=fxp_sub(u[0],u[2],fmt1)
    q1=fxp_mul(fxp_sub(u[1],u[3],fmt1),W4_1,fmt1,fmt_tw,fmt1)
    r0=fxp_add(v0,v2,fmt1)
    r1=fxp_add(v1,v3,fmt1)

    p0, p1, q0, q1, r0, r1 = (
        _cv(t,fmt1,fmt2) for t in (p0, p1, q0, q1, r0, r1)
    )

    X0=fxp_add(p0, p1, fmt2)
    X4= fxp_sub(p0, p1, fmt2)
    X2=fxp_add(q0,q1, fmt2)
    X1=fxp_add(r0, r1, fmt2)
    X3=np.conj(fxp_sub(r0, r1, fmt2))

    X_rfft=np.array([X0, X1, X2, X3, X4])

    X_fx_full=fxp_to_float(X_rfft, stage_formats[-1])
    return X_fx_full


###############################################################################
# ADC quantization model: 12-bit Q1.11
###############################################################################


def adc_quantize_q1_11(x):
    scale=2048.0
    code=np.round(x*scale)
    code=np.clip(code, -2048, 2047)
    return code/scale


###############################################################################
# Main test + MSE
###############################################################################


if __name__ == "__main__":
    Fs=8
    N=8

    amp=0.9
    n=np.arange(N)
    x_analog=0.9 * np.sin(2 * np.pi * 1 * n / N) + 0.5 * np.cos(2 * np.pi * 3 * n / N)

    x_q=adc_quantize_q1_11(x_analog)

    X_np_full=np.fft.rfft(x_q, n=N)
    X_fx_full=dif_fft_radix2_fixedpoint(x_q)

    mse_all=np.mean(np.abs(X_fx_full - X_np_full) ** 2)

    rmse_all=np.sqrt(mse_all)
    mag_np=np.abs(X_np_full)
    nrmse=rmse_all / (np.mean(mag_np)+1e-12)

    print("===== Results =====")
    print(f"RMSE: {rmse_all:.2f}")
    print(f"Mean magnitude (NumPy): {np.mean(mag_np):.2f}")
    print(f"Normalized RMSE: {nrmse*100:.2f}%")

    # The RTL upscales its Q1.11 input by 3 bits (Q2.14) and ends at Q9.7, so
    # its output codes equal this model's final-stage codes: float * 128.
    # Format per line: "index real imag" (signed decimal Q9.7 codes),
    # matching the RTL testbench (fft_out.txt) for direct diff comparison.
    RTL_OUTPUT_SCALE=4096
    output_file=os.path.join(runs_dir, "fft_py_out.txt")
    with open(output_file,"w") as f:
        for i in range(N//2+1):
            real_val= int(np.real(X_fx_full[i])*RTL_OUTPUT_SCALE)
            imag_val= int(np.imag(X_fx_full[i])*RTL_OUTPUT_SCALE)
            f.write(f"{i} {real_val} {imag_val}\n")

    print(f"\nFFT output written to: {output_file}")

    # -------------------------------------------------------------------------
    # Frequency domain output is being plotted: fixed-point FFT vs NumPy FP64 reference
    # -------------------------------------------------------------------------
    freqs=np.fft.rfftfreq(N,d=1.0/Fs)
    mag_fx=np.abs(X_fx_full)
    mag_ref=mag_np

    plt.figure(figsize=(9,4))
    plt.plot(freqs, mag_ref, label="NumPy FFT (FP64)", linewidth=1.2)
    plt.plot(
        freqs,
        mag_fx,
        label="Fixed-Point FFT (16-bit)",
        linestyle="--",
        marker="o",
        markersize=3,
    )
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("Magnitude")
    plt.title("FFT Magnitude Comparison")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()

    plot_file= os.path.join(runs_dir,"fft_magnitude.png")
    plt.savefig(plot_file,dpi=150)
    print(f"Frequency-domain plot written to: {plot_file}")