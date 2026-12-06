"""GW Signal Lab — exploratory gravitational-wave strain analysis."""
import io
import json
import csv
import importlib.metadata as md
import numpy as np
from scipy import signal

FS = 4096
GPS = 1126259462.391

def demo(seed=42, fs=FS):
    """Synthetic chirp, not a physical waveform or a real detection."""
    t = np.arange(-16*fs, 16*fs)/fs
    rng = np.random.default_rng(seed)
    def chirp(delay):
        x = t-delay+0.55
        y = np.zeros_like(t)
        m = (x >= 0) & (x < 0.55)
        u = x[m]
        y[m] = signal.chirp(u, 35, .55, 250, method="quadratic") * np.sin(np.pi*u/.55)**2
        return y
    return t, 1e-21*(rng.normal(0,1,t.size)+2.5*chirp(0)), 1e-21*(rng.normal(0,1,t.size)-2.5*chirp(.007)), fs

def process(t, strain, fs, low=35, high=350):
    """Off-source Welch PSD, frequency-domain whitening, zero-phase bandpass."""
    t, strain = np.asarray(t), np.asarray(strain)
    if not (0 < low < high < fs/2):
        raise ValueError("Band must lie strictly below Nyquist.")
    if t.ndim != 1 or strain.ndim != 1 or len(t) != len(strain) or len(t) < 2 or not np.all(np.isfinite(t)) or not np.all(np.isfinite(strain)) or not np.allclose(np.diff(t), 1/fs, rtol=1e-5, atol=1e-9):
        raise ValueError("Invalid or non-finite strain.")
    off = strain[(t >= -14) & (t < -2)]
    if off.size < 8*fs:
        raise ValueError("At least 8 seconds of off-source data required.")
    f, psd = signal.welch(off, fs=fs, nperseg=2*fs, noverlap=fs, average="median")
    if not np.any(psd > 0):
        raise ValueError("Zero noise PSD.")
    floor = np.median(psd[psd > 0])*1e-8
    freq = np.fft.rfftfreq(len(strain), 1/fs)
    norm = np.sqrt(np.maximum(np.interp(freq, f, psd), floor)*fs/2)
    tapered = signal.detrend(strain)*signal.windows.tukey(len(strain), .1)
    white = np.fft.irfft(np.fft.rfft(tapered)/norm, n=len(strain))
    sos = signal.butter(4, [low,high], fs=fs, btype="bandpass", output="sos")
    filtered = signal.sosfiltfilt(sos,white)
    return filtered, f, psd

def lag_scan(t, h, l, fs, center=0.0, width=.6):
    """Pearson r for L1 delayed relative to H1. Positive lag = L1 later."""
    t,h,l = map(np.asarray,(t,h,l))
    if t.ndim != 1 or h.shape != t.shape or l.shape != t.shape or not np.all(np.isfinite(h)) or not np.all(np.isfinite(l)) or fs <= 0 or width <= 0:
        raise ValueError("Invalid correlation input.")
    idx = np.flatnonzero((t >= center-width) & (t < center))
    maxlag = int(.010*fs)
    if len(idx)<10 or idx[0]<maxlag or idx[-1]+maxlag>=len(t):
        raise ValueError("Invalid lag window.")
    a = h[idx]-np.mean(h[idx])
    shifts = np.arange(-maxlag,maxlag+1)
    r = []
    for k in shifts:
        b = l[idx+k]-np.mean(l[idx+k])
        d = np.linalg.norm(a)*np.linalg.norm(b)
        r.append(np.clip(np.dot(a,b)/d,-1,1) if d else 0.)
    return shifts/fs*1000, np.asarray(r)

def parameter_sweep(t,h,l,fs,bands=((35,150),(35,350),(50,250)),widths=(.3,.6,1.0)):
    """Controlled sensitivity analysis; same data and PSD interval for every trial."""
    rows=[]
    for low,high in bands:
        wh,_,_=process(t,h,fs,low,high)
        wl,_,_=process(t,l,fs,low,high)
        for width in widths:
            lag,r=lag_scan(t,wh,wl,fs,width=width)
            _,control=lag_scan(t,wh,wl,fs,center=-3,width=width)
            i=int(np.argmax(np.abs(r)))
            rows.append({"low_hz":low,"high_hz":high,"window_s":width,
                         "lag_ms":float(lag[i]),"pearson_r":float(r[i]),
                         "control_max_abs_r":float(np.max(np.abs(control))),
                         "at_lag_boundary":bool(i in (0,len(lag)-1))})
    return rows

def self_test():
    t,h,l,fs = demo()
    wh,f,p = process(t,h,fs)
    wl,_,_ = process(t,l,fs)
    lag,r = lag_scan(t,wh,wl,fs)
    best = int(np.argmax(np.abs(r)))
    assert np.isfinite(wh).all() and np.all(p>=0)
    assert abs(lag[best]-7)<1, (lag[best],r[best])
    assert r[best]<0
    assert np.all(np.diff(f)>0)
    try:
        process(t,h,fs,400,100)
    except ValueError:
        pass
    else:
        raise AssertionError("Invalid band accepted")
    print("Synthetic regression tests passed; recovered lag %.3f ms" % lag[best])

def main():
    import streamlit as st
    import matplotlib.pyplot as plt
    st.set_page_config(page_title="GW Signal Lab", page_icon="🌊", layout="wide")
    st.title("GW Signal Lab")
    st.caption("v0.2 · Reproducible gravitational-wave signal exploration")
    st.caption("Gravitational-wave open-data laboratory · exploratory research, not a detection pipeline")
    @st.cache_data(show_spinner="Downloading GWOSC strain…")
    def real_data():
        from gwpy.timeseries import TimeSeries
        start = int(GPS)-16
        end = start+32
        h = TimeSeries.fetch_open_data("H1",start,end,sample_rate=FS)
        l = TimeSeries.fetch_open_data("L1",start,end,sample_rate=FS)
        fs = int(h.sample_rate.value)
        if fs != int(l.sample_rate.value) or len(h)!=len(l) or abs(h.t0.value-l.t0.value)>1e-7:
            raise ValueError("Detector sample grids differ.")
        t = float(h.t0.value)-GPS+np.arange(len(h))/fs
        return t,h.value,l.value,fs
    with st.sidebar:
        st.header("Experiment controls")
        mode = st.radio("Dataset",["Synthetic validation","GW150914 · real GWOSC strain"])
        low,high = st.slider("Bandpass (Hz)",20,600,(35,350),5)
        width = st.slider("Correlation window (s)",.10,1.0,.60,.05)
        seed = st.number_input("Synthetic random seed",0,99999,42,1)
        st.caption("The event is already known. No independent detection claim.")
    if mode.startswith("Synthetic"):
        t,h,l,fs = demo(int(seed))
        st.info("SIMULATED DATA · injected L1 delay = +7 ms, inverted polarity. Not LIGO data.")
    else:
        try:
            t,h,l,fs = real_data()
        except Exception as e:
            st.error("GWOSC download failed. Check internet access and try again. No simulated data substituted.")
            st.code(str(e))
            st.stop()
        st.warning("REAL DATA · GW150914, H1/L1, GPS 1126259462.391. Data-quality flags have not been checked.")
    try:
        wh,f,ph = process(t,h,fs,low,high)
        wl,_,pl = process(t,l,fs,low,high)
        lag,r = lag_scan(t,wh,wl,fs,width=width)
        _,control = lag_scan(t,wh,wl,fs,center=-3,width=width)
    except ValueError as e:
        st.error(str(e))
        st.stop()
    best = int(np.argmax(abs(r)))
    a,b,c = st.columns(3)
    a.metric("Best relative lag (L1−H1)",f"{lag[best]:+.2f} ms")
    b.metric("Signed Pearson r",f"{r[best]:+.3f}")
    c.metric("Off-source max |r|",f"{np.max(abs(control)):.3f}")
    st.caption("Lag and correlation are exploratory, dependent on filter and window. The off-source control is not a p-value.")
    if best in (0,len(lag)-1):
        st.warning("Peak lies at the lag-search boundary; the estimate may be constrained by the search range.")
    tab1,tab2,tab3,tab4,tab5 = st.tabs(["Time series","Noise spectrum","Time–frequency","Correlation","Sensitivity study"])
    def show(fig):
        fig.tight_layout()
        st.pyplot(fig)
        buf=io.BytesIO()
        fig.savefig(buf,format="png",dpi=180,bbox_inches="tight")
        plt.close(fig)
        return buf.getvalue()
    with tab1:
        mask=(t>=-1)&(t<=.5)
        fig,ax=plt.subplots(2,1,figsize=(10,6),sharex=True)
        ax[0].plot(t[mask],h[mask],label="H1",lw=.7)
        ax[0].plot(t[mask],l[mask],label="L1",lw=.7,alpha=.7)
        ax[0].set_ylabel("Raw strain (dimensionless)")
        ax[1].plot(t[mask],wh[mask],label="H1",lw=1)
        ax[1].plot(t[mask],wl[mask],label="L1",lw=1,alpha=.7)
        ax[1].set_ylabel("Whitened bandpassed amplitude")
        ax[1].set_xlabel("Seconds relative to reference")
        for x in ax:
            x.axvline(0,color="gray",ls="--")
            x.legend()
            x.grid(alpha=.2)
        st.download_button("Save waveform PNG",show(fig),"waveforms.png","image/png")
    with tab2:
        fig,ax=plt.subplots(figsize=(9,4))
        ax.loglog(f[1:],np.sqrt(ph[1:]),label="H1")
        ax.loglog(f[1:],np.sqrt(pl[1:]),label="L1")
        ax.axvspan(low,high,alpha=.15)
        ax.set(xlabel="Frequency (Hz)",ylabel="ASD (strain / sqrt(Hz))",xlim=(10,fs/2))
        ax.legend()
        st.download_button("Save ASD PNG",show(fig),"asd.png","image/png")
    with tab3:
        detector=st.radio("Detector",["H1","L1"],horizontal=True)
        x=wh if detector=="H1" else wl
        mask=(t>=-1)&(t<=.5)
        ff,tt,s=signal.spectrogram(x[mask],fs,nperseg=256,noverlap=224,scaling="density")
        keep=(ff>=low)&(ff<=high)
        fig,ax=plt.subplots(figsize=(9,4))
        db=10*np.log10(np.maximum(s[keep],1e-15))
        im=ax.pcolormesh(tt+t[mask][0],ff[keep],db,shading="auto",cmap="magma")
        fig.colorbar(im,ax=ax,label="Whitened PSD (dB re 1/Hz)")
        ax.set(xlabel="Seconds relative to reference",ylabel="Frequency (Hz)")
        st.download_button("Save spectrogram PNG",show(fig),"spectrogram.png","image/png")
        st.caption("STFT: 256 samples, 224 overlap; finite time/frequency resolution.")
    with tab4:
        fig,ax=plt.subplots(figsize=(9,4))
        ax.plot(lag,r,label="Event window")
        ax.plot(lag,control,label="Off-source control",alpha=.7)
        ax.axvline(lag[best],ls="--",color="gray")
        ax.set(xlabel="L1−H1 lag (ms)",ylabel="Pearson r",ylim=(-1,1))
        ax.legend()
        st.download_button("Save correlation PNG",show(fig),"correlation.png","image/png")
    with tab5:
        st.subheader("Parameter sensitivity")
        st.write("Compare three frequency bands and three time windows on the same strain. These nine trials quantify sensitivity to analysis choices, not statistical confidence.")
        @st.cache_data(show_spinner="Running nine controlled experiments…")
        def cached_sweep(t,h,l,fs):
            return parameter_sweep(t,h,l,fs)
        if st.checkbox("Run parameter sweep",key="run_sweep"):
            rows=cached_sweep(t,h,l,fs)
            st.dataframe(rows,hide_index=True,use_container_width=True)
            fig,ax=plt.subplots(figsize=(8,4))
            for a,b in sorted({(x["low_hz"],x["high_hz"]) for x in rows}):
                subset=[x for x in rows if (x["low_hz"],x["high_hz"])==(a,b)]
                ax.plot([x["window_s"] for x in subset],[x["lag_ms"] for x in subset],marker="o",label=f"{a}–{b} Hz")
            ax.set(xlabel="Window duration (s)",ylabel="Best lag (ms)")
            ax.legend()
            ax.grid(alpha=.2)
            show(fig)
            out=io.StringIO()
            writer=csv.DictWriter(out,fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
            st.download_button("Export sweep CSV",out.getvalue(),"sensitivity.csv","text/csv")
    st.subheader("Export reproducible experiment")
    metadata={"dataset":mode,"reference_gps":GPS if mode.startswith("GW") else None,"sample_rate_hz":fs,"bandpass_hz":[low,high],"off_source_psd_s":[-14,-2],"correlation_window_s":[-width,0],"control_window_s":[-3-width,-3],"lag_ms":float(lag[best]),"pearson_r":float(r[best]),"synthetic_seed":int(seed) if mode.startswith("Synthetic") else None,"method":"median Welch PSD; tapered FFT whitening; Butterworth zero-phase filter","warning":"Exploratory only; no calibrated SNR, false alarm probability or parameter inference."}
    metadata["software_versions"]={p:md.version(p) for p in ("numpy","scipy","matplotlib","streamlit","gwpy")}
    metadata["analysis_version"]="0.2"
    metadata["detectors"]=["H1","L1"]
    metadata["peak_at_lag_boundary"]=bool(best in (0,len(lag)-1))
    buf=io.StringIO()
    np.savetxt(buf,np.column_stack((t,h,l,wh,wl)),delimiter=",",header="relative_seconds,H1_strain,L1_strain,H1_processed,L1_processed",comments="")
    st.download_button("Download strain and processed CSV",buf.getvalue(),"strain.csv","text/csv")
    st.download_button("Download experiment JSON",json.dumps(metadata,indent=2),"experiment.json","application/json")
    st.markdown("Data: [GWOSC](https://gwosc.org/) · Method reference: [GWpy public data tutorial](https://gwpy.readthedocs.io/en/stable/quickstart/).")
    st.caption("No matched filtering, template bank, parameter estimation or statistical detection significance is implemented.")

if __name__=="__main__":
    import sys
    if "--self-test" in sys.argv:
        self_test()
    else:
        main()
