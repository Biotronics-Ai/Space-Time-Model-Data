# V32 Rev13 — ispat ve kaynak denetimi

## Kapsam

Bu denetim, ana teoremin ve aşağıdaki seçilmiş sonuçların ispatlarının
yeniden türetilmesini, ayrı yazılmış sayısal kontrolleri ve LaTeX kaynak
tutarlılığı kontrolünü içerir. Denetimi makaleyi güncelleyen aynı asistan
yürüttü. Dışarıdan bağımsız bir matematikçi tarafından yapılan hakemlik
veya 203 matematiksel ifadenin tümünün satır satır biçimsel doğrulaması
yapılmadı. Sayısal kontrol, genel teoremin ispatının yerini tutmaz.

## Ana teorem — yeniden türetim

Her bağlamın ağırlığı \(\pi_s>0\) olsun ve sonlu, boş olmayan ortak
katlama ailesi \(\mathcal F\) üzerinde
\(m_s=\min_{F\in\mathcal F}J_s(F)\) tanımlansın.
Bağlama göre seçim yapan politika her bağlamda \(m_s\) değerini
seçebilir. Sabit politika ise aynı \(F\)'yi bütün bağlamlarda kullanır.
Dolayısıyla

\[
\begin{aligned}
J_{\rm ad}&=\sum_s\pi_s m_s,\\
J_{\rm fix}-J_{\rm ad}
 &=\min_{F\in\mathcal F}\sum_s\pi_s[J_s(F)-m_s]\ge0 .
\end{aligned}
\]

Her terim negatif değildir. Sonlu ailede minimum elde edilir ve ağırlıklar
pozitif olduğu için farkın sıfır olması, bütün bağlamların ortak bir
minimizatörü bulunmasına eşdeğerdir. Her \(|\widehat J_s(F)-J_s(F)|\le
\epsilon\) için tahmini minimizatör \(\widehat F_s\) seçilirse
\(J_s(\widehat F_s)\le\widehat J_s(\widehat F_s)+\epsilon
\le\widehat J_s(F_s^*)+\epsilon\le m_s+2\epsilon\).
Ağırlıklı ortalama aynı sınırı verir.

Bu, genel bir sonlu karar özdeşliğinin belirtilen bilgi, döngü-rütbesi
ve dinamik sızıntı kaybına uygulanmasıdır. Yenilik iddiası, bu kayıp ile
evre içi ve evreler arası katlamaların birlikte belirlenmesine ilişkindir.
Bütün sheaf, kernel veya Hilbert modellerine karşı koşulsuz üstünlük
sonucu çıkmaz.

## Dört düğümlü tanık — ayrı hesap

Üçgen ve bir yaprak için başlangıç döngü rütbesi 1, A ve B bölümlerinin
bölüm grafiği rütbeleri sırasıyla 0 ve 1'dir. 16 eş olasılıklı işaret
durumu tek tek sayılarak koşullu entropiler yeniden hesaplandı.
Projeksiyon matrislerinden iki çapraz sızıntı da \(2/9\) bulundu.

| Bağlam | A kaybı | B kaybı |
|---|---:|---:|
| 0 | 1/4 | 1/2 + 2/9 |
| 1 | (3/4)h₂(1/3) + 1/4 + 2/9 | 0 |

Eş bağlam ağırlıklarıyla \(J_{\rm ad}=1/8\),
\(J_{\rm fix}=13/36\) ve fark \(17/72\) elde edilir.
Bu sonuç aynı önceden hesaplanmış katlama sözlüğünü kullanan sabit
politikaya göredir. Bağlama göre seçim yapabilen bir karşılaştırıcı da
aynı sonucu elde edebilir.

## Diğer ispatların hedefli kontrolü

| Sonuç | Yeniden kontrol edilen adım | Kapsam ve sınır |
|---|---|---|
| Graf bölümleme | \(b_1=|E|-|V|+1\); dış kenarlar ayrı tutulduğunda fark \(\sum_B b_1(G[B])\) | Bağlı bloklar ve bağlı graf gerekir. Tüm basit bağlı graflar, 5 düğüme kadar kontrol edildi. |
| Doğrusal sızıntı | \(P=SS^*,\ R=(I-P)LS\), \(R^*R=S^*L^2S-(S^*LS)^2\) | \(S^*S=I,\ L=L^*\) gerekir. \(L\succeq0\) ise Duhamel integralinden \( \|e^{-tL}S-Se^{-tS^*LS}\|\le t\|R\|\) çıkar. |
| Doğrusal olmayan izleme | \(e=x-Sz\) için üst türev \(\mathrm D^+\|e\|\le\mu\|e\|+\|r(z)\|\) | Tek taraflı Lipschitz koşulu ve çözümlerin varlığı gerekir. Grönwall integrali verir. |
| Farklı boyutlar | \(\|P_i-P_j\|_F^2=d_i+d_j-2\mathrm{Tr}(P_iP_j)\); \(\mathrm{Tr}(P_iP_j)\le\min(d_i,d_j)\) | Ortak ortamda ortogonal projeksiyonlar gerekir. Boyut farkı tek başına fiziksel kuvvet belirlemez. |
| Yüksek mertebe | Tek eksik adil işaret, kalanlar sabitken pariteyi dengeler | En az üç değişkende tüm ikili marjinaller eşit olabilir. Tüm ortak veriye erişen modele karşı ayrım değildir. |
| Kernel | \(c^*Kc=\|\sum_i c_i\phi(x_i)\|^2\ge0\) | Tüm değerlendirmelerde aynı özellik haritası gerekir. Dinamik yönlülük tek başına PSD garantisi vermez. |
| Model sınıfları | Sonlu alanda \(k(x,x')=1_{x=x'}\) ve uygun doğrusal okuma herhangi bir tabloyu temsil eder | Genel sınıflara mutlak ayrışma iddiasını engeller. Sınırlı arayüz ve bütçe ile ayrı tanık gerekir. |
| Fiziksel geri etki | Belirtilen ters kanalın iz-uzaklığı optimal ayırt edilebilirliği verir, sıralı, iz koruyan ileri işlem erken marjinali değiştirmez | Geri kanalı varsaymak fiziksel varlığını kanıtlamaz. |
| Kriptografi | Anahtar entropisi sınırı ve belirtilen erişim modeli birbirinden ayrıldı | Somut genel saldırgan maliyeti alt sınırı ve fiziksel güvenlik üstünlüğü çıkarılmadı. |

## Sayısal ve kaynak kontrolleri

Araçlar klasöründeki audit_rev13.py çalıştırıldı. Sonuçlar
validation/outputs/audit_rev13.json dosyasında yer alır. Kontroller
19.353 bağlı blok bölümlemesi, 4.000 sonlu karar tablosu, 250 pozitif
yarı tanımlı operatör örneği, 500 boyut/yön örneği, 31 doğrusal olmayan
yörünge zamanı ve 3–9 bitli parite marjinallerini kapsadı. Doğrusal
matris özdeşliğinin en büyük sayısal hatası yaklaşık 5.1×10⁻¹³
oldu. Küçük negatif Gram özdeğeri yaklaşık −5.6×10⁻¹⁵
düzeyinde kayan nokta yuvarlamasıdır.

Önceki doğrulama paketinin yedi birim testi yeniden çalıştırıldı ve
başarılı oldu. LaTeX kaynakta 285 etiket, 203 teorem/önerme/lemma/sonuç
ortamı ve 204 ispat ortamı bulundu. Kaynakta çözümsüz çapraz başvuru
ve yinelenen etiket bulunmadı. BibTeX ve PDF derlemesi tamamlandı.

## Literatür ve deney sınırları

Sheaf dinamiği, dinamik topolojik veri analizi, bilgi darboğazı,
Markov lumpability ve entrogram çalışmalarıyla örtüşen yönler
karşılaştırma metnine eklendi. Literatür taraması bütün olası birleşimlere
karşı öncelik veya yenilik sertifikası sağlamaz.

Gerçek veri deneyleri yeniden çalıştırılmadı. Mevcut kayıtlar korundu.
Appliances ve Household ortak amaç sonuçları ile tahmin kaybı farklı
ölçütlerdir. Topoloji çıkarıldığında iki örnekte seçilen katlamalar
değişmedi. Bağımsız veriyle topoloji katkısını ve fiziksel geri
nedenselliği doğrulayan yeni deney bu revizyonda üretilmedi.
