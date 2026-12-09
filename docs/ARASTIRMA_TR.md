# OONL — 8 Aralık 2026 matematiksel araştırma kaydı

## Kurucu fikir ve geometrik kapsam

OMNL'nin üst modeli OONL (Omnium Omega Number Line). Kullanıcının fikri: Kaynak Sayı dahil tüm sayılar içsel çoklu durum taşır, her sayı küre gibi düşünülebilir; etrafında ± yönler bulunur. Koşula göre mevcut ONL/OMNL mekanizmalarıyla hareket ve hesaplama. Matematikte kendi içsel matematiksel dil, fizikte uygun kuantum durumda süperpozisyon. Tek ortak kaynak merkezi $\Omega_0$ korunur; −0,+0 aynı merkezin içsel yönleridir. $\mathcal X_n=(n,r,\theta,\varphi,\Psi)$ aday temsil; $S^1,S^2,S^3,\ldots,S^{d-1},S(\mathcal H)$ veya değişken yarıçaplı top. Fiziksel kütle/yük/hacim zorunlu değildir. Açı/radyan/derece, norm, mesafe, kuvvet ve oranlar cebire katılabilir; gösterim tek başına işlemi değiştirmez. Çoklu durum iki bileşenle sınırlı değildir.

## R01 — Dört işlem

$A=2I+E$, $B=3I+F$, $E=Z$, $F=\cos\theta Z+\sin\theta X$, $E^2=F^2=I$ iki boyutlu bloklarda. $EF=\cos\theta I+i\sin\theta Y$.

$$A+B=5I+E+F,\quad A-B=-I+E-F$$
$$AB=6I+3E+2F+EF,\quad AB^{-1}=(6I+3E-2F-EF)/8$$

Seçilen $+y$ durumunda $\langle AB\rangle=6+e^{i\theta}$, $\langle AB^{-1}\rangle=(6-e^{i\theta})/8$. Ters sırada eşlenik değerler. Tek boyutlu kalan blokta $E=F=0$, bölüm $2/3$; 2D blok formülü orada geçerli değildir. Genel sonlu gerçekleştirimde $P=E^2$, $B^{-1}=(3P-F)/8+(I-P)/3$. Karmaşık sıralı beklentiler doğrudan Hermit ölçüm değerleri değildir.

| Boyut | Toplam | Fark | Çarpım beklentisi | Bölüm beklentisi |
|---|---:|---:|---|---|
| 1 | 5 | −1 | 6 | 2/3 |
| 2 | 5 | −1 | 6+i | .75−.125i |
| 3 | 5 | −1 | 6+.8i | .733333−.1i |
| 4 | 5 | −1 | 6.2+.933333i | .725−.116667i |
| 5 | 5 | −1 | 6.184615+.861538i | .720513−.107692i |
| ∞ | 5 | −1 | 6.3638850387+.8254331699i | .7045143702−.1031791462i |

10 sonlu boyut, 1–128D; maksimum işlem artığı 5.51e−16. $\mathcal H=\bigoplus_{j=1}^\infty\mathbb C^2$, $w_j=2^{-j}$, $\cos\theta_j=(j^2-1)/(j^2+1)$, $\sin\theta_j=2j/(j^2+1)$. $\langle AB\rangle_\infty=6+\sum_jw_je^{i\theta_j}$. 128 blok sonlu toplamının karmaşık seri hatası en fazla $2^{-128}$; kesme normu $\varepsilon_N=2^{-N/2}$. Bunlar örnek ağırlıklar, kurucu aksiyom değil.

## R02 — Kuantum operatör ve sıralama

$$U_j(t)=e^{-itF_j}=\cos t I-i\sin t F_j,\quad P_j(t)=\sin^2\theta_j\sin^2t$$

$P_\infty(\pi/2)=.7261163579$; 50 geçiş/norm kontrolünde norm hatası yaklaşık 2.22e−16. 128 boyutta farklı uygulama sırası sadakati: π/8 %97.7362, π/4 %49.5633, π/2 %40.8169. 21 işlem sırası karşılaştırması. Geometrik ağırlıkların normalize edilmiş $N$ bloklu olasılık hatası $\le2^{-N}$; uniform dağılım için bu geometrik sınır geçmez. $N\ge2\log_2(1/\varepsilon)$, kesme normu için.

| Kübit eşdeğeri | D | Yoğun matris (teorik) | Açık blok katsayısı |
|---:|---:|---:|---:|
|4|16|4 KiB|128 B|
|8|256|1 MiB|2 KiB|
|12|4096|256 MiB|32 KiB|
|16|65536|64 GiB|512 KiB|
|20|1048576|16 TiB|8 MiB|

20 kübit eşdeğeri durum vektörü 16 MiB, medyan vektör güncelleme 11.04 ms, norm hatası 1.59e−13. 5 ölçüm; yoğun matris büyük örneklerde tahsis edilmedi. $T(D),M(D)=O(D)$ özel blok yapısında, standart yöntemler de bunu sağlar. Hazırlık/ölçüm ve QPU derleme maliyetleri dahil değil.

32.768 kaynağa kadar 36 normal + 12 eşitlik senaryosu; 48/48 sıralama eşleşmesi. Normal 2.274.048→884.352 anahtar (%61.11), 3.651→1.596 s (2.29 kat), önbellekli 4.107 s ve aynı anahtar sayısı. Eşitliklerde altı aşama ve avantaj yok. Sıralama CPU'da, kuantum sıralama algoritması veya dinamik UCM fiziksel geri beslemesi değil.

## Geometri ve grafik görüşmesi

Klasik olasılık grafiği yalnız $P(t)$'yi gösterir; ONL radyal ve OONL küresel koordinat gösterimleri farklı bilgiyi görünür kılar. Önceki örnek ağırlıklı Bloch vektörü:

$$x=-a(1-\cos2t),\quad y=b\sin2t,\quad z=-1+c(1-\cos2t)$$

$a=.22564074163522418$, $b=.8254331699466441$, $c=.7261163578938278$. $P=(1+z)/2$. $t=\pi/4,3\pi/4$ aynı P=.363058179; $y=\pm.825433170$. $r^2=x^2+y^2+z^2$, saflık $(1+r^2)/2$, iz uzaklığı $\|u-v\|/2$, açı $\arccos((u\cdot v)/(\|u\|\|v\|))$, $r^k$ yüksek kuvvetler, $1/r$ ve $P/(1-P)$ yalnız payda sıfır değilse, alan $4\pi r^2$, hacim $4\pi r^3/3$. Önceki görüşmede açısal ayrım 133.473464°, 2.329551 rad, Öklidyen fark 1.650866, iz uzaklığı .825433 bildirildi. Radyan/derece aynı açıyı ifade eder. Küresel alan/hacim fiziksel ölçüm değildir.

$$ (1+x/a)^2+(y/b)^2=1,\qquad z+1=-cx/a $$

Eliptik düzlemsel yörünge; ortalama durumun yarıçapı birden küçük olabilir. Eksenler ayrı kaynak sayıları değildir. Kullanıcının sorduğu grafik ve sayı geometrisi ayrımı korunur.

### Görüşmede bildirilen geometrik tablo

| Evrim parametresi | Yarıçap | Yarıçap² | Saflık (%) |
|---|---:|---:|---:|
|0°|1.000000|1.000000|100|
|22.5°|0.982303|0.964919|98.24595|
|45°|0.898480|0.807266|90.36330|
|90°|0.638881|0.408169|70.40847|
|135°|0.898480|0.807266|90.36330|
|180°|1.000000|1.000000|100|

Bu tablo önceki görüşmenin yuvarlatılmış değerleridir; bağıntılar ve özgün kodlar birincildir. Kullanıcının grafik ekran görüntüsü `figures/original_probability_graph.webp` olarak korunmuştur. Yeni sayısal deney yapılmamıştır.

## Literatür ve ortak UCM

Riemann küresi (bütün genişletilmiş kompleks sayılar tek küre), lif/cebir demetleri (her sayıya ayrı lif), Clifford/dual/hiperbolik cebirler, Bloch geometrisi ve adaptif tensör ağları karşılaştırıldı. Bileşenlerin literatürde bulunması özgünlük veya eşdeğerlik ispatı değildir. Unzero kullanımı iptal edildi; arXiv odaklı kaynaklardan alınan yöntemler [ortak UCM kaydında](ORTAK_UCM_TR.md) belirtilmiştir. Birleşik R01 sonlu boyutlu adaydır; sonsuz boyut, sıkı hata ve QPU performansı açık. Kapalı deneyler yeniden açılmadı.
