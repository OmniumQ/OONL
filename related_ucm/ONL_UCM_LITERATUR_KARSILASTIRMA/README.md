# ONL-UCM — Literatür yöntemlerinin karşılaştırılması
8 Aralık 2026. Mevcut ONL/OMNL/OONL arşivleri değiştirilmedi; kapalı deneyler yeniden açılmadı. Kurucu yeni yasa kabul edilmedi.

## Kaynaklar
- Filimoshina & Shirokov, arXiv:2505.07106, https://arxiv.org/abs/2505.07106 (dejenere Clifford grupları).
- Wagner, arXiv:1108.4294, https://arxiv.org/abs/1108.4294 (cebir demetleri, lif içinde çarpım); arXiv:1008.5101, https://arxiv.org/abs/1008.5101 (lif morfizmaları).
- Ceruti, Lubich & Sulz, arXiv:2201.10291, https://arxiv.org/abs/2201.10291; Kusch & Sulz, arXiv:2610.11747, https://arxiv.org/abs/2610.11747 (rank-adaptif ağlar).
- source/: ONL_UCM_TUTARLILIK_R02/original içinden özgün core.py, r2_model.py, tt_tools.py, wfa_tools.py, feedback_dynamic.csv, feedback_wfa.csv ve RAPOR_TR.md; önceki AR ve OONL kontrol kodları. Kopyalar kaynak olarak saklanmıştır.

## Tekrar üretim
Python, NumPy, SciPy; OPENBLAS_NUM_THREADS=1 python check.py; aynı şekilde dynamics.py ve scale.py. CSV ve JSON sonuçları bu betiklerin gerçek çıktılarıdır. Random seed 20261208. Zamanlar bu ortamda ölçülmüş, genel performans garantisi değildir.

## Cebir
Cl(2,0,1), e1²=e2²=1, ν²=0, farklı üreteçler antikomütatif. 8 blade bileşeni. e1, ν, e1e2 alt cebirlerinde eski AR sırasıyla τ=1,0,-1. 1875 çarpım; 1500 geçerli bölüm, 375 tanımsız. 500 genişletilmiş örnekte toplama/çıkarma/çarpım bağımsız dış cebir yaratma-büzülme matrisleriyle karşılaştırıldı. 462 geçerli özel scalar+vector bölüm ve 38 tekil. Genel multivektör ters algoritması test edilmedi. 512 temel birleşme denetimi; bilineerlik dolayısıyla birleşme genellenir. İki katsayıya projeksiyon 466/500 çarpımda sonucu değiştirir; genel projeksiyon homomorfizma değildir. Eski AR hatası değildir. Farklı yönlerin kareleri ve antikomütasyon, bu aday gerçekleştirim için seçilmiştir.

## Cebir demeti
Trivial Cl(2,0,1) demetinde üç rasyonel çerçeve (cos,sin,radikal ölçek) = (1,0,1), (3/5,4/5,2), (5/13,12/13,1/3). U_i ortak lifteki koordinat dönüşümü; T_ij=U_j^-1 U_i. Lifler arası dört işlem 1200/1200 doğru, koordinatları taşımasız işleyen kontrol 0/1200. Bu kontrol eski ONL'nin tamamı değil. 192 temel çift otomorfizma kontrolü, 27 bileşim kontrolü. Düz/trivial taşıma; genel eğri bağlantı/holonomi çözülmedi. Farklı imzalı veya ranklı Clifford lifleri otomatik izomorf değildir.

## Dinamik UCM
Arşivdeki full-word Fock/ön ek modeli, K=-1,0,1; başlangıç/frekans eşleşmeleri 0/20,1/80; p≤3 ve p≤5; T=.2, h=.005, AS kesme 2e-5, TT her sıkıştırma toleransı 2e-6. Aynı denklemin 12 eski yoğun/adaptif midpoint ve 12 yeni TT midpoint çözümü; referans p≤6 DOP853 (6 çözüm). Geometrik geri besleme, doyumlu nonlineerlik, merkez kuplajı korunur. Yeni yöntem özgün tt_H ve TT kontraksiyonları, SVD rank adaptasyonu, D(t) hareketli çerçevesi kullanır. Asıl published BUG algoritmasının birebir tekrarı değildir. TT, yol biçimli ağaç ağdır. Doğrusal olmayan map, AS seçim maskeleri ve hata değerlendirmesi yoğun katsayıları gerektirir. Yeni temsil 8 boyutlu Clifford radikalini fiziksel dinamiklere eklemez; Z geometrik terimi mevcut nondejenere yön temsilidir. Üç yöntemin genel tümüyle tek dinamik denklemde gerçekleştirilmesi iddia edilmez.

## Hata
Arşiv feedback modeli için parça-doğrusal artık + projeksiyon sıçramaları ile exp(LT) çarpanlı üst sınır sayısal değerlendirildi; finite p≤6 hedefi, interval aritmetiği veya sonsuz boyutlu sertifika değil. Her iki yöntemde 12/12 referans farkları hesaplanan sınır altında, 2/12 hesaplanan sınır 0.01 altında. Ölçülen farklar hepsinde 0.01 altında. Yeni TT, küçük dinamik örnekte eski AS'den daha yavaş ve daha büyük temsil; sıfır sektörlerin de çekirdekleri saklanmaktadır. peak_storage kalıcı katsayı sayısı, old_peak_storage etkin katsayı sayısı (eski algoritma yoğun dizi saklıyor); temp yalnızca tek büyük ara TT nesnesi, tam bellek ölçümü değil.

## Ölçek testi
Arşiv tt_tools.py içindeki bağımsız ürün kaynak z=(1,2i,3)/sqrt(14), yerel faz exp(-i*.317*j), enerji E=sum j. p=4,8,12 dense ve TT; p=16,20,40,100 sadece TT+analitik enerji momenti. Beş ölçümün ortancası, state+energy hesabı dahil. Bu ayrışabilir rank-1 özel durumdur; genel UCM dinamiği, hızlanma veya kuantum donanımı sonucu değildir.
