# Ortak ONL-UCM çalışmaları — 8 Aralık 2026

Bu ek yalnız OMNL/OONL ile bağlantılı 8 Aralık çalışmalarını içerir. İki depoda da bağımsız okunabilmesi için aynı özgün dosyalar bulunur; iki ayrı deney yapılmış anlamına gelmez.

## Clifford ve cebir demeti

$e_1^2=e_2^2=1,\nu^2=0$, farklı üreteçler antikomütatif. Sekiz bileşenli $\mathrm{Cl}_{\mathbb C}(2,0,1)$. Eski $E^2=\tau I$ cebiri $e_1,\nu,e_1e_2$ alt cebirlerinde korunur. 1875 çarpım, 1500 geçerli bölüm (375 tanımsız), 512 temel birleşme kontrolü. Genişletilmiş örneklerde 462 geçerli bölüm, 38 tekil; 466/500 çarpımda iki bileşene projeksiyon sonucu değiştirdi. Genel multivektör ters algoritması denetlenmedi.

$T_{x\to z}=U_z^{-1}U_x$, $A_x\star B_y=T_{x\to z}(A_x)T_{y\to z}(B_y)$. 1200/1200 doğru taşınmış işlem, 0/1200 taşımasız kontrol; 192 temel otomorfizma, 27 bileşim. Taşımasız kontrol eski ONL'nin tamamı değildir; genel eğri bağlantı teoremi yoktur.

## Adaptif tensör ağı

$X_{i_1\ldots i_d}=G_1(i_1)\cdots G_d(i_d)$. 12 eski ve 12 yeni çözüm, 960 adım; maksimum referans farkı ~2.9712e−4. Küçük problem: 0.304 s eski / 5.769 s yeni (~19 kat yavaş). Rank-1 özel durumda mertebe 12: 531441 → 36 katsayı, 23.4 kat hız, enerji farkı 7.71e−13. Mertebe 100: 300 katsayı, analitik kontrol; yoğun dizi oluşturulmadı. BUG integratörü birebir uygulanmadı.

## Bütünleşik R01

$$\mathscr H=\mathbb C^7\otimes\mathrm{Cl}_{\mathbb C}(2,0,1)\otimes\bigoplus_{p\ge0}(\mathbb C^3)^{\otimes p}$$

$$i\nabla_tX=a_RH_{R05}X+a_FH_{X2}X+g\mathcal C_{Cl}X+\mathcal N(X)+\kappa D^\dagger W(X)DX$$

$\mathcal C_{Cl}=L_{e_2}+L_\nu+L_\nu^\dagger$, $D_eX=X_u-T_{v\to u}X_v$, $W_e=(1+\frac14\|D_eX\|^2)(I+gL_{e_2})$, $\nabla_t=\partial_t+U^\dagger\dot U$. Seçiciler $a_R,a_F$ eski iki dinamiğin indirgemesini sağlar. $N_j=.25|X_j|^2X_j/(1+|X_j|^2)$ bir kez eklenir.

$$X_{n+1}=\mathcal R_{RAD}\circ\mathcal P_{AS}\circ\Phi_{h,SORT}(X_n)$$

$$\varepsilon_n=\frac{\varepsilon_{total}-\sum_{j<n}(\delta_j^{AS}+\delta_j^{RAD})}{2(N-n)}$$

$$\|X(T)-\widetilde X(T)\|\le e^{LT}\left[e_0+\int_0^T\|R(t)\|dt+\sum_jJ_j\right]$$

12 indirgeme kontrolü maksimum 1.78e−15; 9 senaryo, 36 çözüm, 1800 adım; maksimum 728 boyut. 728 boyutta hiperbolik/Öklid/eliptik TT katsayısı 406/436/432; referans farkları 0.000483595/0.000402816/0.000514646. SORT 214, AS 153, RAD 5 değişim. SR geri kazanım artığı 5.63e−21; norm bilançosu 3.91e−11. 9/9 gözlenen fark 0.001 altında, 0/9 hesaplanan muhafazakâr analitik sınır 0.001 altında. Kesilmiş kaynakların SR ledger'ı saklanır, dinamiğe geri enjekte edilmez. Tam 44 yöntem ve sonsuz boyutlu genel teorem gösterilmedi. Kuantum donanımında hızlanma kullanıcı hipotezidir; QPU çalışması yok. Deney 1 ve 3 kapalı kaldı.

İlgili özgün kaynaklar: `../related_ucm/ONL_UCM_LITERATUR_KARSILASTIRMA/README.md` ve `../related_ucm/ONL_UCM_BIRLESIK_R01/README.md`. Bu dosyalardaki kod, parametre, ham sonuç ve sınırlamalar birincildir.

## Literatür kaydı

Kaynak README'de kayıtlı arXiv çalışmaları: [2505.07106](https://arxiv.org/abs/2505.07106), [1108.4294](https://arxiv.org/abs/1108.4294), [1008.5101](https://arxiv.org/abs/1008.5101), [2201.10291](https://arxiv.org/abs/2201.10291), [2610.11747](https://arxiv.org/abs/2610.11747). Bunlar 8 Aralık araştırma kayıtlarıdır; bu paketleme sırasında yeni literatür taraması yapılmadı. Unzero kurucu kaynak olarak reddedildi; iptal edilen yaklaşım kullanılmaz.
