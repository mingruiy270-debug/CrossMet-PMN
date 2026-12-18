'use strict';
const button = document.getElementById('lang');
const translations = document.querySelectorAll('[data-zh]');
for (const node of translations) node.dataset.en = node.textContent;
function renderLanguage() {
  const zh = location.hash === '#lang=zh';
  document.documentElement.lang = zh ? 'zh-CN' : 'en';
  document.title = 'CrossMet-PMN · ' + (zh ? '研究报告' : 'Study reports');
  button.textContent = zh ? 'EN' : '中文';
  button.lang = zh ? 'en' : 'zh-CN';
  button.setAttribute('aria-label', zh ? 'Switch to English' : '切换到中文');
  for (const node of translations) node.textContent = node.dataset[zh ? 'zh' : 'en'];
  for (const link of document.querySelectorAll('a[data-study]')) {
    link.hash = zh ? 'lang=zh' : '';
    const group = link.closest('section').querySelector('h2').textContent;
    link.setAttribute('aria-label', [link.textContent.trim(), link.dataset.study, group].join(' · '));
  }
}
button.addEventListener('click', () => { location.hash = location.hash === '#lang=zh' ? '' : 'lang=zh'; });
window.addEventListener('hashchange', renderLanguage);
renderLanguage();
